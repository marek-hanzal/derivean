import { Fn, If, float, max, min, mix, smoothstep, texture, vec2 } from "three/tsl";
import type { Node, Texture, UniformNode, Vector4 } from "three/webgpu";
import { ShadowSize } from "../constant/shadow";
import type { CloudShade } from "../type/CloudShade";

const Tap = 0.75 / ShadowSize;

// Share of direct sunlight a render-space point receives through the clouds. The point is carried back along the
// sun's rays to a map's plane, so a shadow lies where the cloud that casts it stands in the way, at any height of
// ground. The near map is read where it reaches, fading into the far one towards its border (as cascaded shadow
// maps hand over, Dimitrov 2007, docs/credits/rendering.md); beyond the far map the ground takes the cloud over
// the eye.
export function cloudShadow(shade: CloudShade, position: Node<"vec3">): Node<"float"> {
  return Fn(() => {
    const out = float(1).toVar();
    const towardsSun = shade.sun;
    If(towardsSun.y.greaterThan(0).and(shade.places[1].z.greaterThan(0)), () => {
      const invY = max(towardsSun.y, 0.12);
      const place0 = shade.places[0];
      const foot0 = position.xz.sub(towardsSun.xz.mul(position.y.sub(place0.w).div(invY)));
      const at0 = foot0.sub(place0.xy).div(max(place0.z, 1)).add(0.5);
      const edge0 = min(at0, at0.oneMinus());
      const nearHeld = smoothstep(0, 0.06, min(edge0.x, edge0.y)).mul(place0.z.greaterThan(0).select(float(1), float(0)));

      const sample4 = (map: Texture, at: Node<"vec2">) => {
        const tap = (x: number, y: number) => texture(map, at.add(vec2(x, y))).level(float(0)).r;
        return tap(Tap, Tap).add(tap(-Tap, Tap)).add(tap(Tap, -Tap)).add(tap(-Tap, -Tap)).mul(0.25);
      };

      const nearLit = float(1).toVar();
      If(nearHeld.greaterThan(0.001), () => {
        nearLit.assign(sample4(shade.maps[0], at0));
      });

      const farMix = shade.beyond.toVar();
      // Skip all 4 far-map taps whenever the near cloud shadow map fully covers this pixel (~95% of pixels).
      If(nearHeld.lessThan(0.999), () => {
        const place1 = shade.places[1];
        const foot1 = position.xz.sub(towardsSun.xz.mul(position.y.sub(place1.w).div(invY)));
        const at1 = foot1.sub(place1.xy).div(max(place1.z, 1)).add(0.5);
        const edge1 = min(at1, at1.oneMinus());
        const farHeld = smoothstep(0, 0.06, min(edge1.x, edge1.y)).mul(place1.z.greaterThan(0).select(float(1), float(0)));
        If(farHeld.greaterThan(0.001), () => {
          farMix.assign(mix(shade.beyond, sample4(shade.maps[1], at1), farHeld));
        });
      });

      out.assign(mix(farMix, nearLit, nearHeld));
    });
    return out;
  })();
}
