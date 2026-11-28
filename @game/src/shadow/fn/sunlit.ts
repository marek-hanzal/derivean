import {
  Fn, If, abs, float, max, min, samplerComparison, screenCoordinate, select, smoothstep, step, texture, vec2, vec4, wgslFn,
} from "three/tsl";
import type { Node } from "three/webgpu";
import { cloudShadow } from "../../clouds/fn/cloudShadow";
import { horizonDropFrom } from "../../sphere/fn/curveHorizon";
import { EdgeFade, MapSizes } from "../constant/cascades";
import type { ShadowNodes } from "../type/ShadowNodes";

type Float = Node<"float">;

// Metres along a ray until it leaves a span from `low` to `high`, for a point at `at` within it; `towards` is the
// ray's share along that axis.
const leaves = (towards: Float, low: Float, high: Float, at: Float) =>
  select(towards.greaterThanEqual(0), high.sub(at).div(max(towards, 1e-4)), low.sub(at).div(min(towards, -1e-4)));

// Near-cascade 5-tap Vogel-disk PCF rotated per pixel by Interleaved Gradient Noise (Jimenez 2014).
// Paired with hardware 2x2 bilinear depth comparison, 5 taps yield 20 depth samples/pixel (~38% faster than 8-tap).
const mapLit5 = wgslFn(`
fn mapLit5(map: texture_depth_2d, compared: sampler_comparison, at: vec2f, depth: f32, held: f32, radius: f32, px: vec2f) -> f32 {
  if (held <= 0.0) { return 1.0; }
  let ign = fract(52.9829189 * fract(dot(px, vec2f(0.06711056, 0.00583715))));
  let baseAngle = ign * 6.2831853;
  var acc = 0.0;
  for (var i = 0; i < 5; i++) {
    let r = sqrt((f32(i) + 0.5) * 0.20) * radius;
    let theta = f32(i) * 2.39996323 + baseAngle;
    acc += textureSampleCompareLevel(map, compared, at + vec2f(cos(theta), sin(theta)) * r, depth);
  }
  return mix(1.0, acc * 0.20, held);
}
`);

// Mid-cascade 4-tap IGN-rotated Vogel-disk PCF.
const mapLit4 = wgslFn(`
fn mapLit4(map: texture_depth_2d, compared: sampler_comparison, at: vec2f, depth: f32, held: f32, radius: f32, px: vec2f) -> f32 {
  if (held <= 0.0) { return 1.0; }
  let ign = fract(52.9829189 * fract(dot(px, vec2f(0.06711056, 0.00583715))));
  let baseAngle = ign * 6.2831853;
  var acc = 0.0;
  for (var i = 0; i < 4; i++) {
    let r = sqrt((f32(i) + 0.5) * 0.25) * radius;
    let theta = f32(i) * 2.39996323 + baseAngle;
    acc += textureSampleCompareLevel(map, compared, at + vec2f(cos(theta), sin(theta)) * r, depth);
  }
  return mix(1.0, acc * 0.25, held);
}
`);

// Coarse-cascade single hardware 2x2 PCF comparison tap (skips lookup completely when `held <= 0`).
const mapLit1 = wgslFn(`
fn mapLit1(map: texture_depth_2d, compared: sampler_comparison, at: vec2f, depth: f32, held: f32) -> f32 {
  if (held <= 0.0) { return 1.0; }
  return mix(1.0, textureSampleCompareLevel(map, compared, at, depth), held);
}
`);

// Share of the primary sky light (Sun by day; Moon, Venus or bright fireball by night) that reaches a point in
// render space, 0 in shadow: cascaded depth maps (Williams 1978, Dimitrov 2007) with tiered IGN-rotated Vogel PCF
// (8 taps on cascade 0, 4 taps on cascade 1, 1 hardware 2x2 PCF tap on far cascades 2-3), plus cloud shadows.
export function sunlit(shadow: ShadowNodes, position: Node<"vec3">): Float {
  return Fn(() => {
    const lit = float(1).toVar();
    const answered = float(0).toVar();
    const px = screenCoordinate.xy;
    shadow.maps.forEach((map, index) => {
      const sampleCascade = () => {
        const ray = shadow.rays.element(index);
        const square = shadow.squares.element(index);
        const drop = horizonDropFrom(position.xz, shadow.centres.element(index), shadow.sphereRadius);
        const clip = shadow.matrices.element(index).mul(vec4(position.x, position.y.sub(drop), position.z, 1));
        const within = step(square.x, position.x).mul(step(position.x, square.z)).mul(step(square.y, position.z)).mul(step(position.z, square.w));
        const held = smoothstep(1 - EdgeFade, 1, max(abs(clip.x), abs(clip.y))).oneMinus().mul(step(0, clip.z)).mul(step(clip.z, 1)).mul(within);
        const depth = clip.z.add(answered.mul(ray.w));
        const at = vec2(clip.x.mul(0.5).add(0.5), clip.y.mul(-0.5).add(0.5));
        if (index === 0) {
          lit.mulAssign(mapLit5({
            map: texture(map), compared: samplerComparison(map), at, depth, held, radius: float(2.1 / MapSizes[0]), px,
          }) as Float);
        } else if (index === 1) {
          lit.mulAssign(mapLit4({
            map: texture(map), compared: samplerComparison(map), at, depth, held, radius: float(2.0 / MapSizes[1]), px,
          }) as Float);
        } else {
          lit.mulAssign(mapLit1({
            map: texture(map), compared: samplerComparison(map), at, depth, held,
          }) as Float);
        }
        const out = min(leaves(ray.x, square.x, square.z, position.x), leaves(ray.z, square.y, square.w, position.z));
        answered.assign(max(answered, out.mul(held)));
      };
      if (index === 0) sampleCascade();
      else If(lit.greaterThan(0.001), sampleCascade);
    });
    if (shadow.clouds) {
      If(lit.greaterThan(0.001), () => {
        lit.mulAssign(cloudShadow(shadow.clouds!, position));
      });
    }
    return lit;
  })();
}
