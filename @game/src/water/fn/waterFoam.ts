import { wgsl, wgslFn } from "three/tsl";

const foamHelpers = wgsl(`
fn foamHash2(p: vec2f) -> vec2f {
  let k = vec2f(dot(p, vec2f(127.1, 311.7)), dot(p, vec2f(269.5, 183.3)));
  return fract(sin(k) * 43758.5453);
}

fn foamValue(p: vec2f) -> f32 {
  let i = floor(p);
  let f = fract(p);
  let u = f * f * (3.0 - 2.0 * f);
  let a = foamHash2(i).x;
  let b = foamHash2(i + vec2f(1.0, 0.0)).x;
  let c = foamHash2(i + vec2f(0.0, 1.0)).x;
  let d = foamHash2(i + vec2f(1.0, 1.0)).x;
  return mix(mix(a, b, u.x), mix(c, d, u.x), u.y);
}

// Cellular Voronoi bubble ridge distance: 0 at bubble wall (bright foam lace), >0 inside dark water cell.
fn foamCells(p: vec2f, t: f32) -> f32 {
  let n = floor(p);
  let f = fract(p);
  var md = 8.0;
  var md2 = 8.0;
  for (var j = -1; j <= 1; j++) {
    for (var i = -1; i <= 1; i++) {
      let g = vec2f(f32(i), f32(j));
      let rnd = foamHash2(n + g);
      let o = 0.5 + 0.42 * sin(t * 0.85 + 6.28318 * rnd);
      let r = g + o - f;
      let d = dot(r, r);
      if (d < md) {
        md2 = md;
        md = d;
      } else if (d < md2) {
        md2 = d;
      }
    }
  }
  return sqrt(md2) - sqrt(md);
}
`);

// Universal aerated water foam evaluator shared by oceans, lakes, rivers, streams, rapids, and cascades:
// - Evaluates a two-scale cellular Voronoi bubble web advected along `flowDir` (for horizontal surfaces)
//   and rushing vertically downward on steep/vertical cascade & waterfall faces (`normal.y < 0.78`).
// - `aeration` in [0..1] continuously transitions from wispy fading bubble filaments (low) -> delicate
//   lacy cellular web with clear water peeking through (mid) -> dense creamy aerated whitewater (high).
// Returns vec2f(foamCoverage, microBubbleDensity).
export const waterFoamNode = wgslFn(`
fn waterFoam(
  worldPos: vec3f,
  normal: vec3f,
  flowDir: vec2f,
  depth: f32,
  turbulence: f32,
  time: f32,
  range: f32,
  foot: f32
) -> vec2f {
  // 1. Cascade / waterfall vertical aeration (works identically for waterfalls, weir steps, and steep rapids).
  let steepFace = clamp((0.86 - max(normal.y, 0.0)) * 2.2, 0.0, 1.0);
  // 2. Shoreline / riverbank / boulder shallow contact band with organic undulating edge.
  let edgeJitter = (foamValue(worldPos.xz * 0.42 - flowDir * (time * 0.18)) - 0.5) * 0.34
                 + (foamValue(worldPos.xz * 1.15 + time * 0.12) - 0.5) * 0.14;
  let jitterAA = 1.0 - smoothstep(0.35, 2.4, foot);
  let effDepth = max(depth + edgeJitter * jitterAA * min(depth * 2.4, 0.45), 0.0);

  // Two natural coastal / riverbank foam zones (lacy & translucent — never an opaque white paint slab!):
  // - Delicate lacy frothy waterline lip right where waves kiss sand/rock (0 .. 0.26 m smooth depth)
  // - Secondary receding swash lace band slightly further out (0.20 .. 1.05 m) driven by incoming surf energy.
  let contactLip = smoothstep(0.26, 0.01, effDepth) * smoothstep(0.0, 0.025, depth);
  let swashBand = smoothstep(1.05, 0.10, effDepth) * smoothstep(0.0, 0.06, depth) * clamp(0.20 + turbulence * 1.15, 0.0, 1.0);
  let shoreAeration = max(contactLip * 0.68, swashBand * 0.56);

  // Combine shallow contact aeration, open-water breaking/rapids turbulence, and vertical cascade aeration.
  let aeration = clamp(max(max(shoreAeration, turbulence), steepFace * 0.92), 0.0, 1.0);
  if (aeration <= 0.02) { return vec2f(0.0, 0.0); }

  // Far-distance & grazing-angle anti-aliasing: smoothly replace fine Voronoi cells with area-averaged surf wash.
  let detailFade = (1.0 - smoothstep(45.0, 150.0, range)) * (1.0 - smoothstep(0.16, 0.80, foot));

  // Build flow-aligned horizontal coordinates (stretched gently downwind into natural Langmuir spindrift streaks!)
  // and vertically rushing cascade coordinates.
  let fLen = length(flowDir);
  let fUnit = select(vec2f(0.82, 0.57), flowDir / max(fLen, 1e-4), fLen > 0.05);
  let fOrtho = vec2f(-fUnit.y, fUnit.x);
  let advect = time * (0.35 + min(fLen, 6.0) * 0.16);
  let isOpenSea = smoothstep(0.8, 3.0, depth);
  let alongScale = mix(0.85, 0.38, isOpenSea);
  let acrossScale = mix(1.15, 1.45, isOpenSea);
  let horizUv = vec2f(dot(worldPos.xz, fUnit) * alongScale - advect, dot(worldPos.xz, fOrtho) * acrossScale);

  // For waterfalls/cascades, stretch foam into rushing downward streaks along Y!
  let sideCoord = worldPos.x * abs(normal.z) + worldPos.z * abs(normal.x);
  let fallUv = vec2f(sideCoord * 2.4, worldPos.y * 0.95 + time * 4.2);

  // Wind-whipped spindrift filaments break up any large open-ocean whitecap patch into streaky frothy trails.
  let streakEnv = foamValue(vec2f(dot(worldPos.xz, fUnit) * 0.14 - advect * 0.4, dot(worldPos.xz, fOrtho) * 0.62))
                * 0.65
                + foamValue(vec2f(dot(worldPos.xz, fUnit) * 0.34 - advect * 0.8, dot(worldPos.xz, fOrtho) * 1.45))
                * 0.35;
  let spindrift = mix(1.0, smoothstep(0.24, 0.86, streakEnv), isOpenSea * (1.0 - steepFace));

  var lace = 0.0;
  if (detailFade > 0.01) {
    let warp = (foamValue(horizUv * 0.7 + vec2f(0.0, time * 0.15)) - 0.5) * 0.85;
    let c1 = foamCells(horizUv * 1.65 + warp, time * 0.7);
    let c2 = foamCells(horizUv * 3.9 - warp * 0.6, time * 1.1);
    // Crisp delicate bubble web: bright along thin Voronoi walls, deep sea peeking through inside cells!
    let web1 = 1.0 - smoothstep(0.02, 0.16 + aeration * 0.22, c1);
    let web2 = 1.0 - smoothstep(0.015, 0.12 + aeration * 0.18, c2);
    let hLace = clamp(web1 * 0.68 + web2 * 0.52, 0.0, 1.0);

    // Vertical cascade streaks: frothy whitewater ribbons pouring down steps & falls.
    let streak1 = foamValue(fallUv * vec2f(1.5, 0.65));
    let streak2 = foamValue(fallUv * vec2f(3.6, 1.4) + vec2f(0.0, time * 2.4));
    let vLace = smoothstep(0.28, 0.82, streak1 * 0.65 + streak2 * 0.55);

    lace = mix(hLace, vLace, steepFace);
  } else {
    let softN = foamValue(horizUv * 0.85) * 0.6 + foamValue(horizUv * 2.1 + vec2f(3.7, 1.9)) * 0.4;
    let softLace = smoothstep(0.32, 0.88, softN);
    lace = mix(softLace, 0.44, smoothstep(0.75, 4.2, foot));
  }

  // Translucent feathery sea-foam: NO solid opaque white-paint blob on open water (keep dense core only on cascades!).
  let cascadeCore = smoothstep(0.45, 0.92, steepFace) * 0.55;
  let crestCore = smoothstep(0.72, 1.0, aeration) * 0.24 * spindrift;
  let wispy = smoothstep(0.92 - aeration * 0.95, 1.02 - aeration * 0.32, lace) * aeration * spindrift;
  let openCap = mix(0.88, 0.68, isOpenSea * (1.0 - steepFace));
  let foamMask = clamp(wispy * 0.85 + crestCore + cascadeCore, 0.0, openCap);
  // Subtle micro-bubble sparkle density for subsurface teal-grey -> crisp white crest shading.
  let bubble = clamp(smoothstep(0.25, 0.88, foamMask) * (0.55 + 0.45 * detailFade), 0.0, 1.0);
  return vec2f(foamMask, bubble);
}
`, [foamHelpers]);

// Soft optical wave-interference caustics projected along `sunDir` onto submerged sand, reefs & riverbeds.
// Smooth curved filaments (no harsh Voronoi polygons) that shimmer subtly and anti-alias cleanly with `foot`.
export const waterCausticsNode = wgslFn(`
fn waterCaustics(
  floorWorld: vec3f,
  sunDir: vec3f,
  depth: f32,
  time: f32,
  range: f32,
  foot: f32
) -> f32 {
  if (depth <= 0.04 || depth > 14.0 || sunDir.y <= 0.04 || range > 75.0 || foot > 0.95) { return 0.0; }
  let proj = floorWorld.xz + sunDir.xz * (depth / max(sunDir.y, 0.28));
  var p = proj * 1.12;
  var acc = 0.0;
  var amp = 0.55;
  let rot = mat2x2f(0.80, -0.60, 0.60, 0.80);
  for (var i = 0; i < 3; i++) {
    let fi = f32(i);
    let drift = vec2f(time * (0.42 + fi * 0.14), -time * (0.31 - fi * 0.11));
    let w = sin(p.x + cos(p.y * 1.15 + drift.x) * 1.55 + drift.y)
          + cos(p.y + sin(p.x * 1.08 - drift.y) * 1.55 - drift.x);
    acc += exp(-abs(w) * 2.5) * amp;
    p = (rot * p) * 1.48 + vec2f(w * 0.40, -w * 0.34);
    amp *= 0.58;
  }
  let net = pow(clamp(acc, 0.0, 1.35), 1.85) * 0.68;
  let shallowIn = smoothstep(0.04, 0.40, depth);
  let deepOut = exp(-depth * 0.20);
  let distOut = (1.0 - smoothstep(20.0, 68.0, range)) * (1.0 - smoothstep(0.16, 0.95, foot));
  return net * shallowIn * deepOut * distOut * smoothstep(0.04, 0.28, sunDir.y);
}
`);
