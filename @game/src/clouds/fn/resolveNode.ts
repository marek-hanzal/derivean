import { wgslFn } from "three/tsl";

// Blends this frame's noisy march into the picture built up over the frames before. Each pixel looks up where its
// cloud was on screen last frame, taking the cloud to sit where its ray first meets a band; what it finds is kept
// only as far as this frame's depth-consistent neighbourhood allows, which stops trails without creating bright
// disocclusion halos along terrain/sky cliff silhouettes or adding grain to open-sky cumulus clouds.
export const resolveNode = wgslFn(`
fn cloudResolve(at: vec2f, direction: vec3f, marched: texture_2d<f32>, remembered: texture_2d<f32>, linear: sampler,
    halfDepthTex: texture_2d<f32>, halfSize: vec2f, fullSize: vec2f,
    pastClip: mat4x4f, pastMoved: vec4f, eye: vec3f, datum: f32, range0: vec4f, range1: vec4f, range2: vec4f,
    texel: vec2f, persistence: f32) -> vec4f {
  let now = textureSampleLevel(marched, linear, at, 0.0);
  var reach = 40000.0;
  for (var band = 0; band < 3; band++) {
    var range = range0;
    if (band == 1) { range = range1; } else if (band == 2) { range = range2; }
    if (range.z <= 0.0) { continue; }
    let low = range.x - datum - eye.y;
    let high = range.y - datum - eye.y;
    var enter = 800.0;
    if (low > 0.0) { enter = low / max(direction.y, 0.0001); } else if (high < 0.0) { enter = high / min(direction.y, -0.0001); }
    if (enter > 0.0) { reach = min(reach, enter); }
  }
  let turned = pastClip * vec4f(direction * reach, 1.0);
  let clip = turned + pastMoved;
  let past = vec2f(clip.x / clip.w * 0.5 + 0.5, 0.5 - clip.y / clip.w * 0.5);
  // Map reprojected full-res UV (where half-res texel h owns full-res pixel 2*h + 0.5) back into
  // half-res texel-center UV space so stationary reprojection has zero -0.25 texel drift (DREV-042).
  let pastHalfCoord = (past * fullSize - vec2f(0.5)) * 0.5;
  let pastTex = (pastHalfCoord + vec2f(0.5)) / halfSize;
  let found = clip.w > 0.0 && all(past > vec2f(0.0)) && all(past < vec2f(1.0))
      && all(pastTex > vec2f(0.0)) && all(pastTex < vec2f(1.0));
  if (!found || persistence <= 0.0) { return now; }
  let rawBefore = textureSampleLevel(remembered, linear, pastTex, 0.0);
  // Zero-loss early-out on clear sky & foreground terrain pixels where both current & previous frames have zero cloud
  // (skips 10 half-res R32F loads + 8 marched loads + 10 log2 calls on ~40-60% of half-res pixels!).
  if (now.a > 0.9995 && rawBefore.a > 0.9995
      && max(now.r, max(now.g, now.b)) < 1e-4
      && max(rawBefore.r, max(rawBefore.g, rawBefore.b)) < 1e-4) {
    return now;
  }
  let unmoved = vec2f(turned.x, -turned.y) / max(turned.w, 1e-6) * 0.5;
  let parallax = select(1000.0, length((past - unmoved - vec2f(0.5)) / texel), clip.w > 0.0 && turned.w > 0.0);
  let fast = smoothstep(1.0, 4.0, parallax);

  let maxHalf = max(vec2i(halfSize) - vec2i(1), vec2i(0));
  let hPix = clamp(vec2i(floor(at * halfSize)), vec2i(0), maxHalf);
  let zNow = textureLoad(halfDepthTex, hPix, 0).x;
  let logNow = log2(max(zNow, 0.1));

  var least = now;
  var most = now;
  var onSilhouette = false;
  for (var y = -1; y <= 1; y++) {
    for (var x = -1; x <= 1; x++) {
      if (x == 0 && y == 0) { continue; }
      let nHPix = clamp(hPix + vec2i(x, y), vec2i(0), maxHalf);
      let nUv = clamp(at + vec2f(f32(x), f32(y)) * texel, vec2f(0.001), vec2f(0.999));
      let zN = textureLoad(halfDepthTex, nHPix, 0).x;
      // Never expand the clamp box across real terrain/sky depth silhouettes (keeps open-sky clouds 100% smooth!).
      if (abs(log2(max(zN, 0.1)) - logNow) > 0.35) {
        onSilhouette = true;
        continue;
      }
      let beside = textureSampleLevel(marched, linear, nUv, 0.0);
      least = min(least, beside);
      most = max(most, beside);
    }
  }

  let zPast = textureLoad(halfDepthTex, clamp(vec2i(round(pastHalfCoord)), vec2i(0), maxHalf), 0).x;
  let crossedDepth = abs(log2(max(zPast, 0.1)) - logNow) > 0.35;

  // Scale RGB slack with local cloud radiance so dark night skies never ghost bright lightning flash rectangles
  // across viewport borders when turning the camera, while keeping tiny distant puffs steady when camera is calm!
  let histPeak = max(rawBefore.r, max(rawBefore.g, rawBefore.b));
  let peakLum = max(max(most.r, max(most.g, most.b)), max(histPeak * (1.0 - fast) * 0.35, 0.004));
  let edgeTight = select(1.0, 0.15, onSilhouette || crossedDepth);
  let baseSlack = mix(0.08, 0.01, fast) * edgeTight;
  let rgbSlack = peakLum * mix(0.11, 0.015, fast) * edgeTight;
  let slack = (most - least) * mix(0.75, 0.25, fast) + vec4f(rgbSlack, rgbSlack, rgbSlack, baseSlack);
  var effPersistence = persistence;
  if (onSilhouette || crossedDepth) {
    let disoccluded = smoothstep(0.05, 0.20, abs(rawBefore.a - now.a));
    effPersistence *= (1.0 - disoccluded);
  }
  let before = clamp(rawBefore, least - slack, most + slack);
  return mix(now, before, effPersistence);
}
`);
