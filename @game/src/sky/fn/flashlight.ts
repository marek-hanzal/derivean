// Procedural multi-mode handheld LED flashlight (Off / Pocket / Mega Searchlight / Overdrive Flood):
// Dual-lobe optical beam (bright central hotspot + wide spill halo) with physical inverse-square falloff,
// shared across terrain, ocean/river water, and falling rain/snow/dust particles through SkyNodes.
import { Fn, If, dot, float, length, max, mix, smoothstep, vec3 } from "three/tsl";
import type { Node } from "three/webgpu";
import type { SkyNodes } from "../type/SkyNodes";

export interface FlashlightPreset {
  readonly power: number;
  readonly range: number;
  readonly refDist: number;
  readonly innerCos: number;
  readonly outerCos: number;
}

const cosDeg = (deg: number) => Math.cos((deg * Math.PI) / 180);

export const FlashlightPresets: readonly FlashlightPreset[] = [
  // 0: Off
  { power: 0, range: 1, refDist: 1, innerCos: 0.99, outerCos: 0.95 },
  // 1: Pocket LED flashlight — realistic beam for dark trails, cliffs & caves (~95 m reach)
  { power: 1.8, range: 95, refDist: 11, innerCos: cosDeg(10), outerCos: cosDeg(25) },
  // 2: Mega searchlight — stronger than a truck's high beams (~360 m reach across canyons/valleys)
  { power: 5.8, range: 360, refDist: 38, innerCos: cosDeg(15), outerCos: cosDeg(35) },
  // 3: Overdrive floodlight — lights up an entire mountainside & coastline (~1.4 km reach!)
  { power: 14.5, range: 1400, refDist: 145, innerCos: cosDeg(23), outerCos: cosDeg(48) },
];

export function flashlightIrradiance(sky: SkyNodes, worldPos: Node<"vec3">, normal?: Node<"vec3">): Node<"vec3"> {
  return Fn(() => {
    const out = vec3(0).toVar();
    If(sky.flashDir.w.greaterThan(0.001), () => {
      const toFrag = worldPos.sub(sky.flashOrigin.xyz);
      const dist = length(toFrag);
      const range = sky.flashOrigin.w;
      If(dist.lessThan(range), () => {
        const dir = toFrag.div(max(dist, float(1e-4)));
        const cosA = dot(dir, sky.flashDir.xyz);
        const outerCos = sky.flashCone.y;
        If(cosA.greaterThan(outerCos), () => {
          const innerCos = sky.flashCone.x;
          const refDist = sky.flashCone.z;
          const spill = smoothstep(outerCos, innerCos, cosA);
          const hotspot = smoothstep(mix(outerCos, innerCos, 0.35), innerCos, cosA);
          const beam = spill.mul(0.36).add(hotspot.mul(0.64));
          const dNorm = dist.div(max(refDist, float(1)));
          const invSq = float(1).div(dNorm.mul(dNorm).add(1));
          const edgeFade = smoothstep(range, range.mul(0.55), dist);
          const ndl = normal ? max(dot(normal, dir.negate()), float(0)).mul(0.88).add(0.12) : float(1);
          out.assign(vec3(1.0, 0.96, 0.88).mul(sky.flashDir.w).mul(beam).mul(invSq).mul(edgeFade).mul(ndl));
        });
      });
    });
    return out;
  })();
}
