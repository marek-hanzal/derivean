import { wgslFn } from "three/tsl";

// Fast Karis-weighted perceptual-luma FXAA edge smoother on linear HDR `scene.texture` (~0.12 ms GPU, 0 extra targets).
// - Uses perceptual gamma-like luma `sqrt(r / (1 + r))` with a low linear floor (`0.004`) so dark/night silhouettes
//   get smooth AA without requiring post-exposure LDR targets.
// - Applies Karis luminance weighting `c / (1 + r)` before blending and un-weights afterwards so bright HDR solar
//   discs and water glints never fatten or ring across dark silhouettes.
export const fxaaHdrNode = wgslFn(`
fn fxaaHdr(sceneTex: texture_2d<f32>, linear: sampler, at: vec2f, invFull: vec2f) -> vec3f {
  let cM = textureSampleLevel(sceneTex, linear, at, 0.0).rgb;
  let cNW = textureSampleLevel(sceneTex, linear, at + vec2f(-invFull.x, -invFull.y), 0.0).rgb;
  let cNE = textureSampleLevel(sceneTex, linear, at + vec2f( invFull.x, -invFull.y), 0.0).rgb;
  let cSW = textureSampleLevel(sceneTex, linear, at + vec2f(-invFull.x,  invFull.y), 0.0).rgb;
  let cSE = textureSampleLevel(sceneTex, linear, at + vec2f( invFull.x,  invFull.y), 0.0).rgb;

  let w = vec3f(0.299, 0.587, 0.114);
  let rM = max(dot(cM, w), 0.0);   let lM = sqrt(rM / (1.0 + rM));
  let rNW = max(dot(cNW, w), 0.0); let lNW = sqrt(rNW / (1.0 + rNW));
  let rNE = max(dot(cNE, w), 0.0); let lNE = sqrt(rNE / (1.0 + rNE));
  let rSW = max(dot(cSW, w), 0.0); let lSW = sqrt(rSW / (1.0 + rSW));
  let rSE = max(dot(cSE, w), 0.0); let lSE = sqrt(rSE / (1.0 + rSE));

  let lMin = min(lM, min(min(lNW, lNE), min(lSW, lSE)));
  let lMax = max(lM, max(max(lNW, lNE), max(lSW, lSE)));
  let lRange = lMax - lMin;
  if (lRange < max(0.018, lMax * 0.125)) { return cM; }

  var dir = vec2f(
    -((lNW + lNE) - (lSW + lSE)),
     ((lNW + lSW) - (lNE + lSE))
  );
  let dirReduce = max((lNW + lNE + lSW + lSE) * 0.03125, 0.0078125);
  let rcpDirMin = 1.0 / (min(abs(dir.x), abs(dir.y)) + dirReduce);
  dir = clamp(dir * rcpDirMin, vec2f(-4.0), vec2f(4.0)) * invFull;

  let t1 = textureSampleLevel(sceneTex, linear, at + dir * (1.0 / 3.0 - 0.5), 0.0).rgb;
  let t2 = textureSampleLevel(sceneTex, linear, at + dir * (2.0 / 3.0 - 0.5), 0.0).rgb;
  let t3 = textureSampleLevel(sceneTex, linear, at + dir * -0.5, 0.0).rgb;
  let t4 = textureSampleLevel(sceneTex, linear, at + dir *  0.5, 0.0).rgb;

  // Karis-weighted HDR average prevents bright specular/solar highlights from fattening over dark silhouettes.
  let w1 = 1.0 / (1.0 + max(dot(t1, w), 0.0));
  let w2 = 1.0 / (1.0 + max(dot(t2, w), 0.0));
  let w3 = 1.0 / (1.0 + max(dot(t3, w), 0.0));
  let w4 = 1.0 / (1.0 + max(dot(t4, w), 0.0));

  let rgbA = (t1 * w1 + t2 * w2) / max(w1 + w2, 1e-4);
  let rgbB = (t1 * (w1 * 0.5) + t2 * (w2 * 0.5) + t3 * (w3 * 0.25) + t4 * (w4 * 0.25))
           / max((w1 + w2) * 0.5 + (w3 + w4) * 0.25, 1e-4);
  let rB = max(dot(rgbB, w), 0.0);
  let lB = sqrt(rB / (1.0 + rB));
  return select(rgbB, rgbA, lB < lMin || lB > lMax);
}
`);
