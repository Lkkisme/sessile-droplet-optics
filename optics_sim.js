"use strict";
/*
 * Sessile Water Droplet on an OLED Microcavity Display — 3D Ray-Traced Optics
 * Kangkai Liang
 *
 * One dependency-free module, used two ways:
 *   Node.js  : const DropletOptics = require("./optics_sim.js");   (headless physics API)
 *   Browser  : <script src="./optics_sim.js"></script>             (boots the WebGL2 viewport)
 * Lengths are millimetres unless a name ends in Um / Nm. q = n·sinθ is the in-plane wave-vector
 * (in units of k0) that Snell's law conserves across every flat interface of the display stack.
 */
const DropletOptics = (() => {
  const DEG = Math.PI / 180;
  const LAMBDA_UM = [0.622, 0.532, 0.460];              // R, G, B emission peaks
  const LUMA = [0.2126, 0.7152, 0.0722];
  const Q_MAX = 1.35, Q_CUTOFF = 1.50, LUT_NODES = 33;  // q grid; water-borne rays reach q = n_w < 1.35
  const N_ORG = 1.78, N_CPL = 1.95, N_SUP = 1.51, D_CATHODE_NM = 20.5, D_CPL_NM = 65.0;
  const CAVITY = [                                      // second-order top-emitting cavities (+2.2 % wide-view tuning)
    { lambdaNm: 622, fwhmNm: 24, dNm: 305.6, zFrac: 0.22 },
    { lambdaNm: 532, fwhmNm: 22, dNm: 256.5, zFrac: 0.20 },
    { lambdaNm: 460, fwhmNm: 18, dNm: 216.4, zFrac: 0.19 },
  ];
  const COUPON_HALF_MM = 13.0, BEZEL_MM = 1.2, SLAB_DEPTH_MM = 1.65;
  const STAGE_RADIANCE = 0.006, MAX_BOUNCES = 3, MIN_THROUGHPUT = 0.005;
  const ROOM_RADIANCE = 0.022, HORIZON_RADIANCE = 0.19, LAMP_RADIANCE = 42.0;
  const LAMP_COS = [Math.cos(2.5 * DEG), Math.cos(1.4 * DEG)];
  const RED_RADIUS = 0.22, BLUE_RADIUS = 0.25, GREEN_AXES = [0.22, 0.17];   // subpixel shapes, cell units
  const APERTURE_FRACTION = 0.115;                      // recessed PDL emissive well width / cell pitch
  const DEFAULT_STATE = {
    contactAngleDeg: 84.0, dropletRadiusMm: 2.0, glassThicknessMm: 0.55, pdlDepthUm: 2.2, pixelPitchUm: 55.0,
    cavityMode: "microcavity", cavityScale: 1.0, subpixelGrid: true, ambientStrength: 1.0,
  };

  // ---------- small vector / scalar helpers ----------
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const axpy = (a, s, b) => [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]];   // a + s·b
  const normalize = (v) => {
    const len = Math.hypot(v[0], v[1], v[2]);
    if (!(len > 0) || !Number.isFinite(len)) throw new RangeError("direction vector must be finite and non-zero");
    return [v[0] / len, v[1] / len, v[2] / len];
  };
  const clamp = (x, lo, hi) => Math.max(lo, Math.min(hi, x));
  const smoothstep = (e0, e1, x) => { const t = clamp((x - e0) / (e1 - e0), 0, 1); return t * t * (3 - 2 * t); };
  const luminance = (rgb) => LUMA[0] * rgb[0] + LUMA[1] * rgb[1] + LUMA[2] * rgb[2];
  const LAMPS = [normalize([-0.42, -0.30, 0.86]), normalize([0.36, 0.52, 0.78])];   // overhead softboxes

  // ---------- dispersion & Fresnel ----------
  const cauchyWater = (lambdaUm) => 1.3240 + 0.00314 / (lambdaUm * lambdaUm);
  const cauchyGlass = (lambdaUm) => 1.5040 + 0.00420 / (lambdaUm * lambdaUm);
  const NW = LAMBDA_UM.map(cauchyWater), NG = LAMBDA_UM.map(cauchyGlass);

  function fresnelUnpolarized(n1, n2, cosThetaI) {
    const c1 = Math.max(0.0, Math.min(1.0, cosThetaI));
    const eta = n1 / n2, sin2T = eta * eta * (1.0 - c1 * c1);
    if (sin2T >= 1.0) return { R: 1.0, T: 0.0, cosThetaT: 0.0, tir: true };
    const c2 = Math.sqrt(1.0 - sin2T);
    const rs = (n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2), rp = (n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2);
    const R = 0.5 * (rs * rs + rp * rp);
    return { R, T: 1.0 - R, cosThetaT: c2, tir: false };
  }

  // ---------- 2x2 complex transfer-matrix microcavity (complex numbers are [re, im] pairs) ----------
  const cAdd = (a, b) => [a[0] + b[0], a[1] + b[1]];
  const cSub = (a, b) => [a[0] - b[0], a[1] - b[1]];
  const cMul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
  const cDiv = (a, b) => { const m = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m]; };
  const cAbs2 = (a) => a[0] * a[0] + a[1] * a[1];
  const cExpI = (k) => { const e = Math.exp(-k[1]); return [e * Math.cos(k[0]), e * Math.sin(k[0])]; };   // exp(i·k)
  const cSqrtUp = (a) => {                                                                            // root with Im >= 0
    const m = Math.hypot(a[0], a[1]), re = Math.sqrt(Math.max(0, 0.5 * (m + a[0]))), im = Math.sqrt(Math.max(0, 0.5 * (m - a[0])));
    return a[1] < 0 ? [-re, im] : [re, im];
  };
  const C_ONE = [1, 0];

  // Radiance emitted into the glass superstrate by a horizontal dipole at height zFrac·d above the Ag anode.
  function cavityRadiance(q, lambdaNm, dNm, zFrac) {
    const t = clamp((lambdaNm - 450) / 200, -0.2, 1.3), k0 = (2 * Math.PI) / lambdaNm;
    const index = [[0.055 + 0.015 * t, 2.65 + 1.65 * t], [N_ORG, 0], [0.16 + 0.05 * t, 2.35 + 1.45 * t], [N_CPL, 0], [N_SUP, 0]];
    const eps = index.map((n) => cMul(n, n)), kz = eps.map((e) => cSqrtUp([e[0] - q * q, e[1]]));
    const AG = 0, ORG = 1, CATHODE = 2, CPL = 3, SUP = 4;
    let sum = 0;
    for (let tm = 0; tm < 2; tm++) {
      const y = tm ? kz.map((k, j) => cDiv(k, eps[j])) : kz;   // TE: k_z, TM: k_z / N²
      const r = (i, j) => cDiv(cSub(y[i], y[j]), cAdd(y[i], y[j]));
      const tr = (i, j) => cAdd(C_ONE, r(i, j));               // t = 2·y_i / (y_i + y_j) = 1 + r
      const film = (r1, t1, r2, t2, layer, dLayerNm) => {      // Airy sum of a single film
        const p = cExpI([kz[layer][0] * k0 * dLayerNm, kz[layer][1] * k0 * dLayerNm]), p2 = cMul(p, p);
        const den = cAdd(C_ONE, cMul(cMul(r1, r2), p2));
        return [cDiv(cAdd(r1, cMul(r2, p2)), den), cDiv(cMul(cMul(t1, t2), p), den)];
      };
      const [rCap, tCap] = film(r(CATHODE, CPL), tr(CATHODE, CPL), r(CPL, SUP), tr(CPL, SUP), CPL, D_CPL_NM);
      const [rTop, tTop] = film(r(ORG, CATHODE), tr(ORG, CATHODE), rCap, tCap, CATHODE, D_CATHODE_NM);
      const transmittance = cAbs2(tTop) * y[SUP][0] / y[ORG][0];
      const phase = 2 * k0 * kz[ORG][0] * dNm;
      const aBot = cMul(r(ORG, AG), cExpI([phase * zFrac, 0])), aTop = cMul(rTop, cExpI([phase * (1 - zFrac), 0]));
      const roundTrip = 1 / cAbs2(cSub(C_ONE, cMul(aBot, aTop)));
      const standing = tm ? cAbs2(cSub(C_ONE, aBot)) * (kz[ORG][0] / N_ORG) ** 2 : cAbs2(cAdd(C_ONE, aBot));
      sum += 0.5 * standing * roundTrip * transmittance;
    }
    return sum * Math.sqrt(1 - (q / N_SUP) ** 2) / Math.sqrt(1 - (q / N_ORG) ** 2);   // cosθ_sup / cosθ_org
  }

  function buildMicrocavityLUT(params) {
    const lut = new Float32Array(LUT_NODES * 3), nodeQ = (k) => (Q_MAX * k) / (LUT_NODES - 1);
    if (params && params.cavityMode === "lambertian") {
      for (let k = 0; k < LUT_NODES; k++) lut.fill(nodeQ(k) < N_SUP ? 1.0 : 0.0, 3 * k, 3 * k + 3);
      return lut;
    }
    const cavityScale = params?.cavityScale ?? 1.0;
    CAVITY.forEach((cav, ch) => {
      const sigma = cav.fwhmNm / 2.35482, column = [];
      for (let k = 0; k < LUT_NODES; k++) {
        let sum = 0;
        for (let j = 0; j < 25; j++) {                         // Gaussian spectrum over λ0 ± 2.5σ
          const x = -2.5 + (5 * j) / 24;
          sum += Math.exp(-0.5 * x * x) * cavityRadiance(nodeQ(k), cav.lambdaNm + x * sigma, cav.dNm * cavityScale, cav.zFrac);
        }
        column.push(sum);
      }
      for (let k = 0; k < LUT_NODES; k++) lut[3 * k + ch] = column[k] / column[0];
    });
    return lut;
  }

  function sampleLUT(lut, q) {
    const qc = Math.max(0, q), u = (Math.min(qc, Q_MAX) / Q_MAX) * (LUT_NODES - 1);
    const i = Math.min(LUT_NODES - 2, Math.floor(u)), f = u - i, fade = 1 - smoothstep(Q_MAX, Q_CUTOFF, qc);
    return [0, 1, 2].map((ch) => (lut[3 * i + ch] * (1 - f) + lut[3 * i + 3 + ch] * f) * fade);
  }

  // Exact 2D circular-well geometric overlap for a subpixel recessed by the pixel-definition layer (PDL).
  function pdlApertureVisibility(q, hPdlUm, apertureWidthUm, nEnc = N_SUP) {
    if (hPdlUm <= 0) return 1.0;
    const sinTheta = Math.min(0.999, q / nEnc), tanTheta = sinTheta / Math.sqrt(1 - sinTheta * sinTheta);
    const u = clamp((hPdlUm * tanTheta) / Math.max(2.5, apertureWidthUm), 0.0, 1.0);
    return (2.0 / Math.PI) * (Math.acos(u) - u * Math.sqrt(1.0 - u * u));
  }
  const apertureWidthUm = (state) => state.apertureWidthUm ?? APERTURE_FRACTION * state.pixelPitchUm;

  // ---------- energy-conserving Diamond-PenTile subpixel matrix ----------
  const diamondArea = (r) => 2 * r * r - (4 - Math.PI) * (0.3 * r * Math.SQRT1_2) ** 2;
  const SUBPIXEL_FILL = [diamondArea(RED_RADIUS), 2 * Math.PI * GREEN_AXES[0] * GREEN_AXES[1], diamondArea(BLUE_RADIUS)];
  const sdDiamond = (px, py, r) => {                            // rounded diamond, signed distance in cell units
    const s = r * Math.SQRT1_2, c = 0.3 * s;
    const ex = Math.abs(px + py) * Math.SQRT1_2 - (s - c), ey = Math.abs(px - py) * Math.SQRT1_2 - (s - c);
    return Math.hypot(Math.max(ex, 0), Math.max(ey, 0)) + Math.min(Math.max(ex, ey), 0) - c;
  };
  const sdOval = (px, py, sgn) =>                               // oval elongated along (1, sgn)/√2
    (Math.hypot(((px + sgn * py) * Math.SQRT1_2) / GREEN_AXES[0], ((px - sgn * py) * Math.SQRT1_2) / GREEN_AXES[1]) - 1) * GREEN_AXES[1];

  // RGB mask at an OLED-plane point; its cell average is 1 for every footprint, so resolved subpixels and the
  // unresolved white screen carry the same mean radiance. footprintUm (one pixel) sets the edge anti-aliasing and
  // resolveUm (the lens blur spot) the blend to white; the 0.5·w² inset cancels the area a blurred convex edge
  // gains (Steiner formula).
  function subpixelMask(xoMm, pitchUm, footprintUm, resolveUm = footprintUm) {
    const ux = (xoMm[0] * 1000) / pitchUm, uy = (xoMm[1] * 1000) / pitchUm;
    const fx = ux - Math.floor(ux), fy = uy - Math.floor(uy), wx = fx - Math.round(fx), wy = fy - Math.round(fy);
    const w = clamp((0.7 * footprintUm) / pitchUm, 0.003, 0.4), blend = smoothstep(0.35 * pitchUm, 1.15 * pitchUm, resolveUm);
    const sd = [sdDiamond(wx, wy, RED_RADIUS), Math.min(sdOval(fx - 0.5, wy, 1), sdOval(wx, fy - 0.5, -1)), sdDiamond(fx - 0.5, fy - 0.5, BLUE_RADIUS)];
    return sd.map((dist, ch) => ((1 - smoothstep(-w, w, dist + 0.5 * w * w)) / SUBPIXEL_FILL[ch]) * (1 - blend) + blend);
  }

  // ---------- scene ----------
  const horizonStudio = (dz) => ROOM_RADIANCE + HORIZON_RADIANCE * Math.exp(-9.0 * (dz - 0.12) * (dz - 0.12));
  const envLight = (dir) => horizonStudio(dir[2])
    + LAMP_RADIANCE * LAMPS.reduce((s, lamp) => s + smoothstep(LAMP_COS[0], LAMP_COS[1], dot(dir, lamp)), 0);
  const dropletGeometry = (state) => {
    const thetaC = state.contactAngleDeg * DEG, R = state.dropletRadiusMm / Math.sin(thetaC);
    return { a: state.dropletRadiusMm, R, C: [0, 0, -R * Math.cos(thetaC)] };
  };

  // Deterministic backward trace of one camera ray, per RGB wavelength. Diagnostics follow the green channel.
  function traceDropletRayCPU(rayOrigin, rayDir, state, lut) {
    const s = Object.assign({}, DEFAULT_STATE, state), o = rayOrigin, d = normalize(rayDir);
    const { R, C } = dropletGeometry(s), hg = s.glassThicknessMm, aperture = apertureWidthUm(s), footprintUm = s.footprintUm ?? 0;
    const out = {
      hitDroplet: false, surface: "background", linearRGB: [0, 0, 0], q: 0, thetaGlassDeg: 0, alphaIncDeg: 0,
      fresnelR: 0, bounces: 0, tir: false, pathPoints3D: [o.slice()], reflectPoints3D: [],
    };
    const oled = (q, ch, xo, footprint) => sampleLUT(lut, q)[ch] * pdlApertureVisibility(q, s.pdlDepthUm, aperture, N_SUP)
      * (s.subpixelGrid ? subpixelMask(xo, s.pixelPitchUm, footprint)[ch] : 1.0);
    const airRadiance = (p, dir, ch) => {                       // radiance arriving along an air ray leaving point p
      if (dir[2] >= -1e-6) return s.ambientStrength * envLight(dir);
      const t = -p[2] / dir[2];
      if (Math.max(Math.abs(p[0] + t * dir[0]), Math.abs(p[1] + t * dir[1])) > COUPON_HALF_MM) {
        const graze = smoothstep(0.0, 0.18, -dir[2]);
        return s.ambientStrength * (horizonStudio(dir[2]) * (1 - graze) + STAGE_RADIANCE * graze);
      }
      const q = Math.hypot(dir[0], dir[1]);                     // surrounding dry screen, unresolved
      return fresnelUnpolarized(1.0, NG[ch], -dir[2]).T * sampleLUT(lut, q)[ch] * pdlApertureVisibility(q, s.pdlDepthUm, aperture, N_SUP);
    };
    const wetChannel = (ch, P, n, diag) => {
      const nw = NW[ch], ng = NG[ch], cosI = -dot(d, n), f = fresnelUnpolarized(1.0, nw, cosI), dRefl = axpy(d, 2 * cosI, n);
      let L = f.R * airRadiance(P, dRefl, ch), throughput = f.T, p = P, record = diag;
      let dw = normalize(axpy([d[0] / nw, d[1] / nw, d[2] / nw], cosI / nw - f.cosThetaT, n));
      if (diag) {
        diag.q = nw * Math.hypot(dw[0], dw[1]);
        Object.assign(diag, { fresnelR: f.R, alphaIncDeg: Math.acos(clamp(cosI, 0, 1)) / DEG, thetaGlassDeg: Math.asin(Math.min(1, diag.q / ng)) / DEG });
        diag.reflectPoints3D = [P, axpy(P, dRefl[2] < -1e-2 ? Math.min(2.6, -P[2] / dRefl[2]) : 2.6, dRefl)];
      }
      for (let bounce = 0; bounce <= MAX_BOUNCES && throughput >= MIN_THROUGHPUT; bounce++) {
        const pc = axpy(p, -1, C), hb = dot(pc, dw), tWall = -hb + Math.sqrt(Math.max(0, hb * hb - dot(pc, pc) + R * R));
        const tBase = dw[2] < -1e-7 ? -p[2] / dw[2] : Infinity;
        if (tBase < tWall) {                                    // flat glass base: sample the OLED through the cover glass
          const pb = axpy(p, tBase, dw), q = nw * Math.hypot(dw[0], dw[1]), fWG = fresnelUnpolarized(nw, ng, -dw[2]);
          const shift = (hg * (nw / ng)) / Math.sqrt(1 - (q / ng) ** 2), xo = [pb[0] + shift * dw[0], pb[1] + shift * dw[1]];
          L += throughput * fWG.T * oled(q, ch, xo, bounce === 0 ? footprintUm : Infinity);
          if (record) { record.pathPoints3D.push(pb, [xo[0], xo[1], -hg]); record = null; }
          throughput *= fWG.R; p = pb; dw = [dw[0], dw[1], -dw[2]];
        } else {                                                // inner water-air wall: partial escape or TIR
          const pw = axpy(p, tWall, dw), ni = [(C[0] - pw[0]) / R, (C[1] - pw[1]) / R, (C[2] - pw[2]) / R];
          const cosW = -dot(dw, ni), fWA = fresnelUnpolarized(nw, 1.0, cosW);
          if (!fWA.tir) L += throughput * fWA.T * airRadiance(pw, normalize(axpy([nw * dw[0], nw * dw[1], nw * dw[2]], nw * cosW - fWA.cosThetaT, ni)), ch);
          else if (diag) diag.tir = true;
          if (record) record.pathPoints3D.push(pw);
          throughput *= fWA.R; p = pw; dw = axpy(dw, 2 * cosW, ni);
        }
        if (diag && bounce < MAX_BOUNCES && throughput >= MIN_THROUGHPUT) diag.bounces++;
      }
      return L;
    };

    // Case A: the spherical cap (z >= 0) is met before the display plane.
    const oc = axpy(o, -1, C), bHalf = dot(oc, d), disc = bHalf * bHalf - dot(oc, oc) + R * R;
    const tCap = disc > 0 ? -bHalf - Math.sqrt(disc) : -1;
    if (tCap > 0 && o[2] + tCap * d[2] >= 0) {
      const P = axpy(o, tCap, d), n = [(P[0] - C[0]) / R, (P[1] - C[1]) / R, (P[2] - C[2]) / R];
      out.hitDroplet = true; out.surface = "droplet"; out.pathPoints3D.push(P);
      for (let ch = 0; ch < 3; ch++) out.linearRGB[ch] = wetChannel(ch, P, n, ch === 1 ? out : null);
      return out;
    }
    // Case B: flat dry display at z = 0 (or the dark stage beyond the coupon edge).
    const tPlane = d[2] < -1e-7 ? -o[2] / d[2] : -1;
    if (tPlane > 0) {
      const ph = axpy(o, tPlane, d), q = Math.hypot(d[0], d[1]);
      out.pathPoints3D.push(ph);
      if (Math.max(Math.abs(ph[0]), Math.abs(ph[1])) > COUPON_HALF_MM) {
        out.surface = "stage"; out.linearRGB.fill(s.ambientStrength * STAGE_RADIANCE);
        return out;
      }
      for (let ch = 0; ch < 3; ch++) {
        const ng = NG[ch], fAG = fresnelUnpolarized(1.0, ng, -d[2]), shift = hg / (ng * Math.sqrt(1 - (q / ng) ** 2));
        const xo = [ph[0] + shift * d[0], ph[1] + shift * d[1]];
        out.linearRGB[ch] = fAG.T * oled(q, ch, xo, footprintUm) + fAG.R * s.ambientStrength * envLight([d[0], d[1], -d[2]]);
        if (ch === 1) {
          Object.assign(out, { surface: "screen", q, fresnelR: fAG.R, alphaIncDeg: Math.acos(clamp(-d[2], 0, 1)) / DEG, thetaGlassDeg: Math.asin(q / ng) / DEG });
          out.pathPoints3D.push([xo[0], xo[1], -hg]);
        }
      }
      return out;
    }
    out.linearRGB.fill(s.ambientStrength * envLight(d));
    return out;
  }

  // ---------- WebGL2 shaders (matches CPU droplet/coupon optics + 3D display-module slab & optical stage) ----------
  const glFloat = (v) => v.toFixed(7), glVec3 = (v) => `vec3(${v.map(glFloat).join(", ")})`;
  const GLSL_VERT = `#version 300 es
precision highp float;
void main() {   // fullscreen triangle generated from gl_VertexID, no vertex buffers
  gl_Position = vec4(float((gl_VertexID << 1) & 2) * 2.0 - 1.0, float(gl_VertexID & 2) * 2.0 - 1.0, 0.0, 1.0);
}`;
  const GLSL_FRAG = `#version 300 es
precision highp float;
precision highp int;
uniform vec2 uResolution;
uniform vec3 uCamPos, uCamRight, uCamUp, uCamFwd;
uniform float uTanHalfFov, uPixelConeRad, uLensBlur, uExposure, uAmbient;
uniform vec4 uDrop;    // contact radius a, sphere radius R, sphere-centre height, cover-glass thickness h_g [mm]
uniform vec4 uPixel;   // PDL depth [um], well width [um], pixel pitch [um], subpixel matrix on/off
uniform vec3 uMicrocavityLUT[${LUT_NODES}];
uniform int uSamples;
out vec4 fragColor;

const vec3 NW = ${glVec3(NW)};
const vec3 NG = ${glVec3(NG)};
const vec3 FILL = ${glVec3(SUBPIXEL_FILL)};
const vec3 LAMP_A = ${glVec3(LAMPS[0])};
const vec3 LAMP_B = ${glVec3(LAMPS[1])};
const vec2 LAMP_COS = vec2(${glFloat(LAMP_COS[0])}, ${glFloat(LAMP_COS[1])});
const vec2 GREEN_AXES = vec2(${glFloat(GREEN_AXES[0])}, ${glFloat(GREEN_AXES[1])});
const float COUPON = ${glFloat(COUPON_HALF_MM)};
const float SLAB_HALF = ${glFloat(COUPON_HALF_MM + BEZEL_MM)};
const float SLAB_Z = -${glFloat(SLAB_DEPTH_MM)};
const vec3 BACKDROP = vec3(0.0033, 0.0044, 0.0070);   // display-referred #0b0e14
const vec2 JITTER[4] = vec2[4](vec2(0.125, 0.375), vec2(-0.375, 0.125), vec2(0.375, -0.125), vec2(-0.125, -0.375));

vec2 fresnel(float n1, float n2, float cosI) {   // (R, cos theta_t); R = 1 marks total internal reflection
  float c1 = clamp(cosI, 0.0, 1.0), eta = n1 / n2, sin2T = eta * eta * (1.0 - c1 * c1);
  if (sin2T >= 1.0) return vec2(1.0, 0.0);
  float c2 = sqrt(1.0 - sin2T);
  float rs = (n1 * c1 - n2 * c2) / (n1 * c1 + n2 * c2), rp = (n2 * c1 - n1 * c2) / (n2 * c1 + n1 * c2);
  return vec2(0.5 * (rs * rs + rp * rp), c2);
}

vec3 lutSample(float q) {   // manual linear interpolation of the 33-node L(q) table
  float qc = max(q, 0.0), u = min(qc, ${glFloat(Q_MAX)}) / ${glFloat(Q_MAX)} * ${glFloat(LUT_NODES - 1)};
  int i = int(min(floor(u), ${glFloat(LUT_NODES - 2)}));
  return mix(uMicrocavityLUT[i], uMicrocavityLUT[i + 1], u - float(i)) * (1.0 - smoothstep(${glFloat(Q_MAX)}, ${glFloat(Q_CUTOFF)}, qc));
}

float pdlVisibility(float q) {
  if (uPixel.x <= 0.0) return 1.0;
  float s = min(0.999, q / ${glFloat(N_SUP)}), u = clamp(uPixel.x * s / sqrt(1.0 - s * s) / max(2.5, uPixel.y), 0.0, 1.0);
  return 0.63661977 * (acos(u) - u * sqrt(max(0.0, 1.0 - u * u)));
}

float horizonStudio(float dz) {
  float e = dz - 0.12;
  return ${glFloat(ROOM_RADIANCE)} + ${glFloat(HORIZON_RADIANCE)} * exp(-9.0 * e * e);
}

float envLight(vec3 d) {   // studio room + soft horizon ring + two overhead softbox lamps
  float lamps = smoothstep(LAMP_COS.x, LAMP_COS.y, dot(d, LAMP_A)) + smoothstep(LAMP_COS.x, LAMP_COS.y, dot(d, LAMP_B));
  return uAmbient * (horizonStudio(d.z) + ${glFloat(LAMP_RADIANCE)} * lamps);
}

float sdDiamond(vec2 p, float r) {
  float s = r * 0.70710678, c = 0.3 * s;
  vec2 e = abs(vec2(p.x + p.y, p.x - p.y)) * 0.70710678 - (s - c);
  return length(max(e, 0.0)) + min(max(e.x, e.y), 0.0) - c;
}

float sdOval(vec2 p, float sgn) {
  return (length(vec2(p.x + sgn * p.y, p.x - sgn * p.y) * 0.70710678 / GREEN_AXES) - 1.0) * GREEN_AXES.y;
}

// Diamond-PenTile cell: red diamond at the corners, blue diamond at the centre, green ovals on the edge midpoints.
// Every channel is divided by its fill fraction and blended to 1 as the lens blur spot (uLensBlur pixel footprints)
// outgrows the pitch; the one-pixel footprint itself only anti-aliases the subpixel edges.
vec3 subpixelMask(vec2 xo, float footprintUm) {
  if (uPixel.w < 0.5) return vec3(1.0);
  float pitch = uPixel.z, w = clamp(0.7 * footprintUm / pitch, 0.003, 0.4);
  vec2 f = fract(xo * 1000.0 / pitch), c = f - floor(f + 0.5);
  vec3 sd = vec3(sdDiamond(c, ${glFloat(RED_RADIUS)}), min(sdOval(vec2(f.x - 0.5, c.y), 1.0), sdOval(vec2(c.x, f.y - 0.5), -1.0)), sdDiamond(f - 0.5, ${glFloat(BLUE_RADIUS)}));
  vec3 m = 1.0 - smoothstep(-w, w, sd + 0.5 * w * w);
  return mix(m / FILL, vec3(1.0), smoothstep(0.35 * pitch, 1.15 * pitch, footprintUm * uLensBlur));
}

float airRadiance(vec3 p, vec3 d, int ch) {   // radiance arriving along an air ray that leaves point p
  if (d.z >= -1e-6) return envLight(d);
  vec2 h = p.xy - d.xy * (p.z / d.z);
  if (max(abs(h.x), abs(h.y)) > COUPON) {
    float graze = smoothstep(0.0, 0.18, -d.z);
    return uAmbient * mix(horizonStudio(d.z), ${glFloat(STAGE_RADIANCE)}, graze);
  }
  float q = length(d.xy);
  return (1.0 - fresnel(1.0, NG[ch], -d.z).x) * lutSample(q)[ch] * pdlVisibility(q);
}

bool capHit(vec3 rd, out vec3 P, out vec3 n) {   // first hit of the camera ray on the spherical cap z >= 0
  vec3 C = vec3(0.0, 0.0, uDrop.z), oc = uCamPos - C;
  float b = dot(oc, rd);
  vec3 perp = oc - b * rd;
  float disc = uDrop.y * uDrop.y - dot(perp, perp), t = -b - sqrt(max(disc, 0.0));
  P = uCamPos + t * rd;
  n = (P - C) / uDrop.y;
  return disc > 0.0 && t > 0.0 && P.z >= 0.0;
}

bool directLanding(vec3 rd, out vec2 xo) {   // green landing point on the pixel plane z = -h_g (direct base path)
  vec3 P, n;
  xo = vec2(0.0);
  if (!capHit(rd, P, n)) return false;
  vec3 dw = refract(rd, n, 1.0 / NW.g);
  if (dw.z > -1e-4) return false;
  vec3 pb = P - dw * (P.z / dw.z);
  if (dot(pb.xy, pb.xy) > uDrop.x * uDrop.x) return false;
  float sg = NW.g * length(dw.xy) / NG.g;
  xo = pb.xy + uDrop.w * dw.xy * (NW.g / NG.g) / sqrt(1.0 - sg * sg);
  return true;
}

float wetChannel(vec3 P, vec3 d, vec3 n, int ch, float footprintUm) {
  float nw = NW[ch], ng = NG[ch], R = uDrop.y, cosI = -dot(d, n);
  vec3 C = vec3(0.0, 0.0, uDrop.z);
  vec2 f = fresnel(1.0, nw, cosI);
  float L = f.x * airRadiance(P, d + 2.0 * cosI * n, ch), throughput = 1.0 - f.x;
  vec3 p = P, dw = normalize(d / nw + (cosI / nw - f.y) * n);
  for (int bounce = 0; bounce <= ${MAX_BOUNCES}; bounce++) {
    if (throughput < ${glFloat(MIN_THROUGHPUT)}) break;
    vec3 pc = p - C;
    float hb = dot(pc, dw), tWall = -hb + sqrt(max(hb * hb - dot(pc, pc) + R * R, 0.0));
    float tBase = dw.z < -1e-7 ? -p.z / dw.z : 1e9;
    if (tBase < tWall) {   // flat glass base: sample the OLED through the cover glass
      vec3 pb = p + tBase * dw;
      float q = nw * length(dw.xy), sg = q / ng;
      vec2 fWG = fresnel(nw, ng, -dw.z), xo = pb.xy + uDrop.w * dw.xy * (nw / ng) / sqrt(1.0 - sg * sg);
      L += throughput * (1.0 - fWG.x) * lutSample(q)[ch] * pdlVisibility(q) * subpixelMask(xo, bounce == 0 ? footprintUm : 1e6)[ch];
      throughput *= fWG.x;
      p = pb;
      dw.z = -dw.z;
    } else {               // inner water-air wall: partial escape or total internal reflection
      vec3 pw = p + tWall * dw, ni = (C - pw) / R;
      float cosW = -dot(dw, ni);
      vec2 fWA = fresnel(nw, 1.0, cosW);
      if (fWA.x < 1.0) L += throughput * (1.0 - fWA.x) * airRadiance(pw, normalize(nw * dw + (nw * cosW - fWA.y) * ni), ch);
      throughput *= fWA.x;
      p = pw;
      dw += 2.0 * cosW * ni;
    }
  }
  return L;
}

float dryChannel(vec3 ph, vec3 d, int ch, float footprintUm) {
  float ng = NG[ch], q = length(d.xy), sg = q / ng;
  vec2 fAG = fresnel(1.0, ng, -d.z), xo = ph.xy + uDrop.w * d.xy / (ng * sqrt(1.0 - sg * sg));
  return (1.0 - fAG.x) * lutSample(q)[ch] * pdlVisibility(q) * subpixelMask(xo, footprintUm)[ch] + fAG.x * envLight(vec3(d.xy, -d.z));
}

vec3 stageColor(vec2 h, float footprintUm) {   // display-referred: soft slab contact shadow on an anodised optical breadboard
  float edgeDist = max(max(abs(h.x), abs(h.y)) - SLAB_HALF, 0.0);
  float ao = 0.32 + 0.68 * smoothstep(0.0, 2.2, edgeDist);
  vec2 g = abs(fract(h / 10.0 + 0.5) - 0.5) * 10.0;
  float line = 1.0 - smoothstep(0.03, 0.08 + 0.002 * footprintUm, min(g.x, g.y));
  vec3 board = (vec3(0.012, 0.015, 0.021) + 0.011 * line) * ao;
  return mix(BACKDROP, board, exp(-0.024 * length(h)));
}

bool slabBoxHit(vec3 ro, vec3 rd, out float tHit, out vec3 nHit) {   // 3D display-module coupon [-SLAB_HALF, SLAB_HALF]^2 x [SLAB_Z, 0]
  vec3 s = vec3(rd.x >= 0.0 ? 1.0 : -1.0, rd.y >= 0.0 ? 1.0 : -1.0, rd.z >= 0.0 ? 1.0 : -1.0);
  vec3 inv = s / max(abs(rd), vec3(1e-7));
  vec3 bMin = vec3(-SLAB_HALF, -SLAB_HALF, SLAB_Z), bMax = vec3(SLAB_HALF, SLAB_HALF, 0.0);
  vec3 t0 = (bMin - ro) * inv, t1 = (bMax - ro) * inv;
  vec3 tNear = min(t0, t1), tFar = max(t0, t1);
  tHit = max(max(tNear.x, tNear.y), tNear.z);
  float tExit = min(min(tFar.x, tFar.y), tFar.z);
  if (tHit > tExit || tExit <= 0.0) return false;
  nHit = (tNear.z >= max(tNear.x, tNear.y) ? vec3(0.0, 0.0, 1.0) : (tNear.x >= tNear.y ? vec3(1.0, 0.0, 0.0) : vec3(0.0, 1.0, 0.0))) * (-s);
  return true;
}

vec3 radiance(vec2 frag) {
  vec2 ndc = (2.0 * frag - uResolution) / min(uResolution.x, uResolution.y);
  vec3 rd = normalize(uCamFwd + uTanHalfFov * (ndc.x * uCamRight + ndc.y * uCamUp)), P, n;
  if (capHit(rd, P, n)) {
    // Analytic footprint: push the one-pixel cone through the refraction and measure its spread on the pixel plane.
    float footprintUm = 1e6;
    vec2 x0, x1, x2;
    if (directLanding(rd, x0) && directLanding(normalize(rd + uPixelConeRad * uCamRight), x1) && directLanding(normalize(rd + uPixelConeRad * uCamUp), x2))
      footprintUm = 2000.0 * max(length(x1 - x0), length(x2 - x0));
    return vec3(wetChannel(P, rd, n, 0, footprintUm), wetChannel(P, rd, n, 1, footprintUm), wetChannel(P, rd, n, 2, footprintUm));
  }
  float tBox;
  vec3 nBox;
  if (slabBoxHit(uCamPos, rd, tBox, nBox)) {
    vec3 ph = uCamPos + tBox * rd;
    if (nBox.z > 0.5) {   // top surface z = 0: active OLED window inside dark titanium bezel
      float footprintUm = 2000.0 * uPixelConeRad * tBox / max(-rd.z, 0.02);
      float m = max(abs(ph.x), abs(ph.y));
      if (m <= COUPON)
        return vec3(dryChannel(ph, rd, 0, footprintUm), dryChannel(ph, rd, 1, footprintUm), dryChannel(ph, rd, 2, footprintUm));
      float fBezel = fresnel(1.0, 1.52, -rd.z).x;
      float chamfer = 1.0 - smoothstep(SLAB_HALF - 0.18, SLAB_HALF, m);
      return (vec3(0.0035, 0.0040, 0.0052) * chamfer / uExposure) + 0.35 * fBezel * envLight(vec3(rd.xy, -rd.z));
    }
    // 3D vertical side walls of the display coupon: upper polished cover-glass layer + lower anodised chassis
    float lit = 0.35 + 0.65 * max(dot(nBox, normalize(vec3(-0.5, -0.8, 0.6))), 0.0);
    if (ph.z > -uDrop.w) {
      float fEdge = fresnel(1.0, 1.515, abs(dot(rd, nBox))).x;
      return (vec3(0.028, 0.040, 0.048) * lit / uExposure) + 0.45 * fEdge * envLight(reflect(rd, nBox));
    }
    return vec3(0.010, 0.012, 0.016) * lit / uExposure;
  }
  if (rd.z > -1e-4) return BACKDROP / uExposure;
  float tStage = (SLAB_Z - uCamPos.z) / rd.z;
  if (tStage <= 0.0) return BACKDROP / uExposure;
  float stageFootprint = 2000.0 * uPixelConeRad * tStage / max(-rd.z, 0.02);
  return stageColor(uCamPos.xy + tStage * rd.xy, stageFootprint) / uExposure;
}

void main() {
  vec3 acc = vec3(0.0);
  for (int s = 0; s < uSamples; s++) {
    acc += max(radiance(gl_FragCoord.xy + (uSamples > 1 ? JITTER[s & 3] : vec2(0.0))), 0.0);
  }
  vec3 c = (acc / float(uSamples)) * uExposure;
  float peak = max(c.r, max(c.g, c.b));
  c += 0.22 * max(peak - 0.85, 0.0);   // natural optical/sensor cross-channel bloom on saturated subpixels
  vec3 mapped = mix(c, 0.76 + 0.24 * (1.0 - exp(-(c - 0.76) / 0.24)), step(0.76, c));
  fragColor = vec4(mix(12.92 * mapped, 1.055 * pow(mapped, vec3(1.0 / 2.4)) - 0.055, step(0.0031308, mapped)), 1.0);
}`;

  // ---------- browser viewport: turntable camera, on-demand rendering, HUD overlays, control panel ----------
  const TAN_HALF_FOV = Math.tan(8 * DEG), HOME_DIST_MM = 35.0, HOME_TARGET = [0, 0, 0.55], MAX_POLAR = 88 * DEG;   // macro tele lens
  const REF_POLAR = 62 * DEG, REF_AZIMUTH = -66 * DEG, ORBIT_RATE = 0.006;   // reference 3D view angle
  const RESOLVE_LINES = 165;                        // macro lens PSF blur spots across the short frame side
  const EXPOSURE_TARGET = 0.477;                    // linear value of 72 % sRGB
  const TIR_GLASS_DEG = Math.asin(1 / N_SUP) / DEG; // flat-air escape limit inside the glass (q = 1)
  const UNIFORMS = ["uResolution", "uCamPos", "uCamRight", "uCamUp", "uCamFwd", "uTanHalfFov", "uPixelConeRad", "uLensBlur", "uExposure", "uAmbient", "uDrop", "uPixel", "uMicrocavityLUT", "uSamples"];
  const REFERENCE_RAYS = [   // principal y-z meridian rays at 62°; viewed from φ = -66° they reveal 3D refraction geometry
    { name: "Grazing shiny rim ray", color: "#79c0ff", aim: (g, yH) => 0.955 * yH, slotY: -54,
      info: (t) => `Fresnel R = ${(100 * t.fresnelR).toFixed(0)} %${t.tir ? " + TIR" : ""}` },
    { name: "Upper crescent bright ray", color: "#7ee787", aim: (g, yH) => 0.74 * yH, slotY: -6,
      info: (t) => `q = ${t.q.toFixed(2)}, θ_glass = ${t.thetaGlassDeg.toFixed(1)}°` },
    { name: "Near immersion dark ray", color: "#ff7b72", aim: (g) => -0.78 * g.a, slotY: 48,
      info: (t) => `q = ${t.q.toFixed(2)}, θ_glass = ${t.thetaGlassDeg.toFixed(1)}° ${t.thetaGlassDeg > TIR_GLASS_DEG ? ">" : "<"} ${TIR_GLASS_DEG.toFixed(1)}°` },
  ];

  function bootViewer() {
    const $ = (id) => document.getElementById(id), all = (selector) => Array.from(document.querySelectorAll(selector));
    const canvas = $("glCanvas"), hud = $("hudCanvas");
    if (!canvas || !hud) return;
    const hudCtx = hud.getContext("2d"), state = { ...DEFAULT_STATE }, pointers = new Map();
    const cam = { theta: REF_POLAR, phi: REF_AZIMUTH, dist: HOME_DIST_MM, target: HOME_TARGET.slice(), vTheta: 0, vPhi: 0 };
    let gl = null, uni = null, lut = buildMicrocavityLUT(state), dpr = 1, frame = 0, fastFrame = false, refineTimer = 0, lastTick = 0;
    let probe = null, showRays = false, gesture = null, gizmoTips = [];

    const basis = () => {
      const st = Math.sin(cam.theta), ct = Math.cos(cam.theta), sp = Math.sin(cam.phi), cp = Math.cos(cam.phi);
      return { pos: axpy(cam.target, cam.dist, [st * cp, st * sp, ct]), fwd: [-st * cp, -st * sp, -ct], right: [-sp, cp, 0], up: [-ct * cp, -ct * sp, st] };
    };
    const fail = (message) => { $("glError").textContent = message; $("glError").hidden = false; };

    const initGL = () => {
      gl = gl || canvas.getContext("webgl2", { antialias: false, alpha: false, depth: false, stencil: false, powerPreference: "high-performance" });
      if (!gl) return fail("WebGL2 is required for the 3D viewport, and this browser does not provide it.");
      const program = gl.createProgram();
      let log = "";
      for (const [type, source] of [[gl.VERTEX_SHADER, GLSL_VERT], [gl.FRAGMENT_SHADER, GLSL_FRAG]]) {
        const shader = gl.createShader(type);
        gl.shaderSource(shader, source); gl.compileShader(shader); gl.attachShader(program, shader);
        log += gl.getShaderInfoLog(shader) || "";
      }
      gl.linkProgram(program);
      if (!gl.getProgramParameter(program, gl.LINK_STATUS) && !gl.isContextLost()) return fail(`Shader build failed: ${log} ${gl.getProgramInfoLog(program) || ""}`);
      gl.useProgram(program);
      gl.bindVertexArray(gl.createVertexArray());
      uni = Object.fromEntries(UNIFORMS.map((name) => [name, gl.getUniformLocation(program, name)]));
    };

    const exposure = () => {   // auto-exposure up to the 62° reference angle; grazing views (> 62°) retain 62° ISO gain
      const polar = Math.min(cam.theta, REF_POLAR), dir = [0, Math.sin(polar), -Math.cos(polar)];
      const dry = traceDropletRayCPU(axpy([6, 0, 0], -10, dir), dir, { ...state, ambientStrength: 0, subpixelGrid: false }, lut);
      return EXPOSURE_TARGET / luminance(dry.linearRGB);
    };

    const draw = (samples) => {
      if (!gl || !uni || gl.isContextLost()) return;
      const b = basis(), g = dropletGeometry(state), w = canvas.width, h = canvas.height;
      gl.viewport(0, 0, w, h);
      gl.uniform2f(uni.uResolution, w, h);
      gl.uniform3fv(uni.uCamPos, b.pos); gl.uniform3fv(uni.uCamRight, b.right); gl.uniform3fv(uni.uCamUp, b.up); gl.uniform3fv(uni.uCamFwd, b.fwd);
      gl.uniform1f(uni.uTanHalfFov, TAN_HALF_FOV);
      gl.uniform1f(uni.uPixelConeRad, TAN_HALF_FOV / Math.min(w, h));               // angular radius of one pixel
      gl.uniform1f(uni.uLensBlur, Math.max(1, Math.min(w, h) / RESOLVE_LINES));     // lens blur spot, in pixel footprints
      gl.uniform1f(uni.uExposure, exposure());
      gl.uniform1f(uni.uAmbient, state.ambientStrength);
      gl.uniform4f(uni.uDrop, g.a, g.R, g.C[2], state.glassThicknessMm);
      gl.uniform4f(uni.uPixel, state.pdlDepthUm, apertureWidthUm(state), state.pixelPitchUm, state.subpixelGrid ? 1 : 0);
      gl.uniform3fv(uni.uMicrocavityLUT, lut);
      gl.uniform1i(uni.uSamples, samples);
      gl.drawArrays(gl.TRIANGLES, 0, 3);
    };

    const drawHud = () => {
      const w = hud.clientWidth, h = hud.clientHeight, b = basis(), scale = Math.min(w, h) / (2 * TAN_HALF_FOV);
      const project = (p) => {
        const v = axpy(p, -1, b.pos), z = dot(v, b.fwd);
        return z > 0.05 ? [w / 2 + (dot(v, b.right) / z) * scale, h / 2 - (dot(v, b.up) / z) * scale] : null;
      };
      const stroke = (points, color, dash) => {
        const pts = points.map(project);
        if (pts.length < 2 || pts.includes(null)) return;
        hudCtx.beginPath();
        pts.forEach((p) => hudCtx.lineTo(p[0], p[1]));
        hudCtx.strokeStyle = color; hudCtx.setLineDash(dash); hudCtx.stroke(); hudCtx.setLineDash([]);
      };
      hudCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
      hudCtx.clearRect(0, 0, w, h);
      hudCtx.lineWidth = 1.6; hudCtx.font = "11px ui-monospace, Menlo, Consolas, monospace"; hudCtx.textAlign = "left";
      if (showRays) {
        const g = dropletGeometry(state), dir = [0, Math.sin(REF_POLAR), -Math.cos(REF_POLAR)], yH = g.R * Math.cos(REF_POLAR);
        const center2D = project([0, 0, 0.4 * g.a]);
        const legendTop = w < 680 ? $("topBar").getBoundingClientRect().bottom + 18 : null;
        REFERENCE_RAYS.forEach((ray, i) => {
          const y = ray.aim(g, yH), entry = [0, y, g.C[2] + Math.sqrt(Math.max(0, g.R * g.R - y * y))];
          const trace = traceDropletRayCPU(axpy(entry, -3.2, dir), dir, state, lut), at = project(entry), text = `${ray.name} [${ray.info(trace)}]`;
          stroke(trace.pathPoints3D, ray.color, []);
          if (trace.fresnelR > 0.3) stroke(trace.reflectPoints3D, ray.color, [5, 4]);
          if (legendTop === null && (!at || !center2D)) return;
          const tw = hudCtx.measureText(text).width;
          const tx = legendTop === null ? clamp(center2D[0] - 155 - tw, 12, Math.max(12, center2D[0] - 60)) : 8;
          const ty = legendTop === null ? clamp(center2D[1] + ray.slotY, 130, h - 30) : legendTop + 16 * i;
          if (legendTop === null) {
            hudCtx.beginPath(); hudCtx.moveTo(at[0], at[1]); hudCtx.lineTo(tx + tw + 6, ty - 3);
            hudCtx.strokeStyle = "rgba(217, 224, 234, 0.42)"; hudCtx.lineWidth = 1; hudCtx.stroke();
          }
          hudCtx.strokeStyle = "rgba(11, 14, 20, 0.9)"; hudCtx.lineWidth = 3; hudCtx.strokeText(text, tx, ty);
          hudCtx.fillStyle = ray.color; hudCtx.lineWidth = 1.6; hudCtx.fillText(text, tx, ty);
        });
      }
      if (!probe) return;
      const lines = [`q = n·sinθ   = ${probe.q.toFixed(3)}`, `θ_glass     = ${probe.thetaGlassDeg.toFixed(1)}°`,
        `Fresnel R   = ${(100 * probe.fresnelR).toFixed(1)} %${probe.tir ? " + TIR" : ""}`, `L_cavity(q) = ${luminance(sampleLUT(lut, probe.q)).toFixed(3)}`];
      const bw = 178, bh = 14 * lines.length + 10, x = clamp(probe.sx + 14, 4, Math.max(4, w - bw - 4)), y = clamp(probe.sy + 14, 4, Math.max(4, h - bh - 4));
      stroke(probe.pathPoints3D.slice(1), "#ffffff", []);
      hudCtx.fillStyle = "#ffffff"; hudCtx.beginPath(); hudCtx.arc(probe.sx, probe.sy, 2.5, 0, 2 * Math.PI); hudCtx.fill();
      hudCtx.fillStyle = "rgba(11, 14, 20, 0.85)"; hudCtx.fillRect(x, y, bw, bh);
      hudCtx.strokeStyle = "rgba(148, 163, 184, 0.45)"; hudCtx.lineWidth = 1; hudCtx.strokeRect(x + 0.5, y + 0.5, bw, bh);
      hudCtx.fillStyle = "#e6edf3"; lines.forEach((line, i) => hudCtx.fillText(line, x + 8, y + 17 + 14 * i));
    };

    const drawCurve = () => {   // live L(q) mini plot of the LUT that the shader samples
      const c = $("curveCanvas"), ctx = c.getContext("2d"), w = c.clientWidth, h = c.clientHeight;
      c.width = Math.round(w * dpr); c.height = Math.round(h * dpr);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      let yCap = 1.15;
      for (let idx = 0; idx < lut.length; idx++) yCap = Math.max(yCap, lut[idx] * 1.06);
      const X = (q) => 3 + ((w - 6) * q) / Q_MAX, Y = (v) => h - 4 - ((h - 9) * Math.min(v, yCap)) / yCap;
      const vline = (q, color, dash) => { ctx.beginPath(); ctx.moveTo(X(q), 2); ctx.lineTo(X(q), h - 2); ctx.strokeStyle = color; ctx.setLineDash(dash); ctx.stroke(); ctx.setLineDash([]); };
      ctx.lineWidth = 1.4;
      ["#ff6b6b", "#69db7c", "#74a9ff"].forEach((color, ch) => {
        ctx.beginPath();
        for (let k = 0; k < LUT_NODES; k++) ctx.lineTo(X((Q_MAX * k) / (LUT_NODES - 1)), Y(lut[3 * k + ch]));
        ctx.strokeStyle = color; ctx.stroke();
      });
      vline(1.0, "#ff4d4f", [4, 3]);                              // q = 1: flat-air TIR barrier
      if (probe) vline(Math.min(probe.q, Q_MAX), "#ffffff", []);  // q of the probed ray
    };

    const drawGizmo = () => {
      const c = $("gizmo"), ctx = c.getContext("2d"), size = c.clientWidth, mid = size / 2, b = basis();
      c.width = c.height = Math.round(size * dpr);
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      gizmoTips = [["X", [1, 0, 0], "#ff5d6c"], ["Y", [0, 1, 0], "#69db7c"], ["Z", [0, 0, 1], "#74a9ff"]]
        .map(([name, axis, color]) => ({ name, color, x: mid + 0.36 * size * dot(axis, b.right), y: mid - 0.36 * size * dot(axis, b.up), depth: dot(axis, b.fwd) }))
        .sort((p, q) => q.depth - p.depth);   // far axes first
      ctx.font = "bold 10px system-ui, sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "middle"; ctx.lineWidth = 2;
      for (const tip of gizmoTips) {
        ctx.strokeStyle = ctx.fillStyle = tip.color;
        ctx.beginPath(); ctx.moveTo(mid, mid); ctx.lineTo(tip.x, tip.y); ctx.stroke();
        ctx.beginPath(); ctx.arc(tip.x, tip.y, 8, 0, 2 * Math.PI); ctx.fill();
        ctx.fillStyle = "#0b0e14"; ctx.fillText(tip.name, tip.x, tip.y + 0.5);
      }
    };

    // On-demand loop: a frame is drawn only after a request; fast frames (1 sample) are refined to 4 samples once idle.
    const tick = (now) => {
      frame = 0;
      const dt = Math.min(0.05, Math.max((now - lastTick) / 1000, 1 / 240));
      lastTick = now;
      const coasting = pointers.size === 0 && Math.hypot(cam.vTheta, cam.vPhi) > 1e-4;
      if (coasting) {
        cam.theta = clamp(cam.theta + cam.vTheta * dt, 0, MAX_POLAR); cam.phi += cam.vPhi * dt;
        cam.vTheta *= Math.exp(-6 * dt); cam.vPhi *= Math.exp(-6 * dt);
      }
      const fast = fastFrame || coasting, phiDeg = ((((cam.phi / DEG + 180) % 360) + 360) % 360) - 180;
      fastFrame = false;
      draw(fast ? 1 : 4); drawHud(); drawGizmo();
      $("camPill").textContent = `θ = ${(cam.theta / DEG).toFixed(1)}° · φ = ${phiDeg.toFixed(0)}° · Zoom ${(HOME_DIST_MM / cam.dist).toFixed(1)}×`;
      clearTimeout(refineTimer);
      if (coasting) requestRender(true);
      else if (fast) refineTimer = setTimeout(requestRender, 140);
    };
    const requestRender = (fast) => {
      fastFrame = fastFrame || fast === true;
      if (!frame) frame = requestAnimationFrame(tick);
    };

    const markPreset = (active) => all("[data-preset]").forEach((button) => button.classList.toggle("active", button === active));
    const setView = (view) => { Object.assign(cam, view, { vTheta: 0, vPhi: 0 }); probe = null; markPreset(null); requestRender(); };
    const panBy = (dRight, dUp) => {   // the orbit centre stays at or above the display plane, so the camera does too
      const b = basis();
      cam.target = axpy(axpy(cam.target, dRight, b.right), dUp, b.up);
      cam.target[2] = clamp(cam.target[2], 0, 8);
    };
    const zoomBy = (factor) => { cam.dist = clamp(cam.dist * factor, 0.6, 240); };
    const setProbe = (clientX, clientY) => {   // trace the exact camera ray under the pointer on the CPU
      const b = basis(), rect = canvas.getBoundingClientRect(), k = (2 * TAN_HALF_FOV) / Math.min(rect.width, rect.height);
      const sx = clientX - rect.left, sy = clientY - rect.top;
      const hit = traceDropletRayCPU(b.pos, axpy(axpy(b.fwd, (sx - rect.width / 2) * k, b.right), (rect.height / 2 - sy) * k, b.up), state, lut);
      probe = hit.surface === "droplet" || hit.surface === "screen" ? Object.assign(hit, { sx, sy }) : null;
      drawHud(); drawCurve();
    };

    canvas.addEventListener("pointerdown", (e) => {
      canvas.setPointerCapture(e.pointerId);
      pointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
      gesture = { pan: e.button !== 0 || e.shiftKey, travel: 0, time: e.timeStamp };
      cam.vTheta = cam.vPhi = 0;
    });
    canvas.addEventListener("pointermove", (e) => {
      const p = pointers.get(e.pointerId);
      if (!p) { if (e.pointerType === "mouse") setProbe(e.clientX, e.clientY); return; }
      const dx = e.clientX - p.x, dy = e.clientY - p.y, mmPerPx = (2 * TAN_HALF_FOV * cam.dist) / Math.min(canvas.clientWidth, canvas.clientHeight);
      if (pointers.size === 1 && gesture.pan) panBy(-dx * mmPerPx, dy * mmPerPx);
      else if (pointers.size === 1) {   // turntable orbit with release inertia
        const dt = Math.max((e.timeStamp - gesture.time) / 1000, 1 / 240);
        cam.theta = clamp(cam.theta - dy * ORBIT_RATE, 0, MAX_POLAR); cam.phi -= dx * ORBIT_RATE;
        cam.vTheta = (-dy * ORBIT_RATE) / dt; cam.vPhi = (-dx * ORBIT_RATE) / dt;
      } else {                          // two fingers: pinch zoom + pan
        const other = Array.from(pointers.values()).find((q) => q !== p);
        zoomBy(Math.hypot(p.x - other.x, p.y - other.y) / Math.max(1, Math.hypot(e.clientX - other.x, e.clientY - other.y)));
        panBy(-0.5 * dx * mmPerPx, 0.5 * dy * mmPerPx);
        cam.vTheta = cam.vPhi = 0;
      }
      gesture.travel += Math.hypot(dx, dy); gesture.time = e.timeStamp;
      p.x = e.clientX; p.y = e.clientY;
      probe = null; markPreset(null); requestRender(true);
    });
    const release = (e) => {
      if (!pointers.delete(e.pointerId)) return;
      if (e.timeStamp - gesture.time > 80 || gesture.travel < 6) cam.vTheta = cam.vPhi = 0;   // no fling after a pause or a tap
      if (gesture.travel < 6 && pointers.size === 0 && e.type === "pointerup") setProbe(e.clientX, e.clientY);
      requestRender(true);
    };
    canvas.addEventListener("pointerup", release);
    canvas.addEventListener("pointercancel", release);
    canvas.addEventListener("contextmenu", (e) => e.preventDefault());
    canvas.addEventListener("wheel", (e) => {
      e.preventDefault();
      zoomBy(Math.exp(e.deltaY * (e.deltaMode === 1 ? 0.05 : 0.0015)));
      probe = null; markPreset(null); requestRender(true);
    }, { passive: false });
    canvas.addEventListener("webglcontextlost", (e) => { e.preventDefault(); cancelAnimationFrame(frame); frame = 0; uni = null; });
    canvas.addEventListener("webglcontextrestored", () => { initGL(); requestRender(); });

    $("gizmo").addEventListener("click", (e) => {   // snap to an axis view
      const rect = e.currentTarget.getBoundingClientRect();
      const tip = gizmoTips.slice().reverse().find((t) => Math.hypot(t.x - (e.clientX - rect.left), t.y - (e.clientY - rect.top)) < 11);
      if (tip) setView(tip.name === "Z" ? { theta: 0 } : { theta: MAX_POLAR, phi: tip.name === "X" ? 0 : 90 * DEG });
    });
    all("[data-preset]").forEach((button) => button.addEventListener("click", () => {
      const g = dropletGeometry(state), macro = button.dataset.preset === "macro", s = 0.42 * g.a;
      const ca = Math.cos(REF_AZIMUTH), sa = Math.sin(REF_AZIMUTH);
      setView({
        theta: macro ? REF_POLAR : Number(button.dataset.preset) * DEG, phi: REF_AZIMUTH, dist: macro ? HOME_DIST_MM / 7.5 : HOME_DIST_MM,
        target: macro ? [-s * ca, -s * sa, g.C[2] + Math.sqrt(g.R * g.R - s * s)] : HOME_TARGET.slice(),
      });
      markPreset(button);
    }));
    all("input[data-key]").forEach((input) => {
      const key = input.dataset.key;
      const show = () => { input.parentElement.querySelector("output").textContent = `${Number(input.value).toFixed(Number(input.dataset.digits))} ${input.dataset.unit}`; };
      input.value = state[key];
      show();
      input.addEventListener("input", () => {
        state[key] = Number(input.value);
        if (key === "cavityScale") { lut = buildMicrocavityLUT(state); drawCurve(); }
        show(); probe = null; requestRender(true);
      });
    });
    all("[data-mode]").forEach((button) => button.addEventListener("click", () => {   // falsification switch
      state.cavityMode = button.dataset.mode;
      lut = buildMicrocavityLUT(state);
      all("[data-mode]").forEach((other) => other.classList.toggle("active", other === button));
      probe = null; drawCurve(); requestRender();
    }));
    const syncRayUI = (on) => {
      showRays = on;
      const rayBox = document.querySelector('input[data-toggle="rays"]'), rayBtn = $("rayBtn");
      if (rayBox) rayBox.checked = on;
      if (rayBtn) rayBtn.classList.toggle("active", on);
    };
    const toggles = {
      subpixelGrid: (on) => { state.subpixelGrid = on; },
      studio: (on) => { state.ambientStrength = on ? 1.0 : 0.0; },
      rays: (on) => { syncRayUI(on); },
    };
    all("input[data-toggle]").forEach((box) => {
      toggles[box.dataset.toggle](box.checked);
      box.addEventListener("change", () => { toggles[box.dataset.toggle](box.checked); requestRender(); });
    });
    if ($("rayBtn")) $("rayBtn").addEventListener("click", () => { syncRayUI(!showRays); requestRender(); });
    const setCollapsed = (collapsed) => {
      $("panel").classList.toggle("collapsed", collapsed);
      $("panelToggle").textContent = collapsed ? "Expand" : "Collapse";
      $("panelToggle").setAttribute("aria-expanded", String(!collapsed));
      if (!collapsed) drawCurve();
    };
    $("panelToggle").addEventListener("click", () => setCollapsed(!$("panel").classList.contains("collapsed")));
    setCollapsed(window.innerWidth < 720);

    initGL();
    new ResizeObserver(() => {   // also delivers the first frame
      dpr = Math.min(window.devicePixelRatio || 1, 2.0);
      const w = Math.max(1, Math.round(canvas.clientWidth * dpr)), h = Math.max(1, Math.round(canvas.clientHeight * dpr));
      if (canvas.width !== w || canvas.height !== h) { canvas.width = hud.width = w; canvas.height = hud.height = h; }
      drawCurve(); requestRender();
    }).observe(canvas);
  }

  return {
    DEFAULT_STATE, LAMBDA_UM, Q_MAX, LUT_NODES, GLSL_VERT, GLSL_FRAG, cauchyWater, cauchyGlass, fresnelUnpolarized, buildMicrocavityLUT,
    sampleLUT, pdlApertureVisibility, subpixelMask, envLight, dropletGeometry, traceDropletRayCPU, luminance, bootViewer,
  };
})();

if (typeof module !== "undefined" && module.exports) module.exports = DropletOptics;
if (typeof window !== "undefined" && typeof document !== "undefined") {
  window.DropletOptics = DropletOptics;
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", DropletOptics.bootViewer);
  else DropletOptics.bootViewer();
}
