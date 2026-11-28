import {
  AdditiveBlending, BufferGeometry, DoubleSide, InstancedBufferAttribute, InstancedBufferGeometry, LessEqualDepth, Mesh,
  MeshBasicNodeMaterial, type Object3D, PlaneGeometry,
} from "three/webgpu";
import {
  Fn, attribute, cameraProjectionMatrix, cameraViewMatrix, clamp, exp, float, length, max,
  positionLocal, pow, select, smoothstep, uv, vec3, vec4,
} from "three/tsl";
import type { CelestialComet } from "../../../contract/GameBridge";
import { skyTransmittance } from "../fn/radiance";
import type { SkyNodes } from "../type/SkyNodes";

const MaxComets = 8;

// Renders active periodic (1P/Halley, 2P/Encke, 109P/Swift-Tuttle, 17P/Holmes) and statistical long-period
// comets from S2's CelestialFrame. Each comet draws:
//   - condensed coma + bright pseudo-nucleus
//   - straight pale-blue ionized CO+ tail pointing away from the Sun
//   - wider warm-ivory dust tail curved along the orbit
// All attenuated by atmospheric airmass extinction and sky brightness.
export function createCometVault(parent: Object3D, sky: SkyNodes) {
  const base = new PlaneGeometry(1, 1);
  const geom = new InstancedBufferGeometry();
  geom.index = base.index;
  geom.attributes.position = base.attributes.position;
  geom.attributes.uv = base.attributes.uv;
  geom.instanceCount = 0;

  // Per-instance: 3 ribbons per comet (0 = coma, 1 = blue ion tail, 2 = warm dust tail) -> up to MaxComets * 3 instances.
  const maxInst = MaxComets * 3;
  const originData = new Float32Array(maxInst * 4); // xyz = coma ENU unit dir, w = angular length (rad)
  const axisData = new Float32Array(maxInst * 4);   // xyz = tail axis ENU unit dir, w = angular half-width (rad)
  const styleData = new Float32Array(maxInst * 4);  // rgb = linear tint, w = flux scale

  const originAttr = new InstancedBufferAttribute(originData, 4);
  const axisAttr = new InstancedBufferAttribute(axisData, 4);
  const styleAttr = new InstancedBufferAttribute(styleData, 4);
  geom.setAttribute("aCometOrigin", originAttr);
  geom.setAttribute("aCometAxis", axisAttr);
  geom.setAttribute("aCometStyle", styleAttr);

  const material = new MeshBasicNodeMaterial({
    side: DoubleSide,
    transparent: true,
    depthTest: true,
    depthWrite: false,
    depthFunc: LessEqualDepth,
    blending: AdditiveBlending,
    fog: false,
  });

  material.vertexNode = Fn(() => {
    const orig = attribute("aCometOrigin", "vec4");
    const axis = attribute("aCometAxis", "vec4");
    const q = positionLocal.xy; // [-0.5, 0.5]
    // Tail starts at coma (u = 0) and stretches along axis.xyz by orig.w radians; fallback tangent avoids collapse at exact opposition.
    const along = q.x.add(0.5); // [0, 1]
    const dir = orig.xyz;
    const rawSide = axis.xyz.cross(dir);
    const fallback = select(dir.y.abs().lessThan(0.95), vec3(0, 1, 0), vec3(1, 0, 0)).cross(dir);
    const sideVec = select(length(rawSide).greaterThan(1e-3), rawSide, fallback);
    const side = sideVec.div(max(length(sideVec), 1e-4));
    // Fan tail slightly wider as it moves away from the coma.
    const width = axis.w.mul(float(0.35).add(along.mul(1.35)));
    const worldDir = dir.add(axis.xyz.mul(along.mul(orig.w))).add(side.mul(q.y.mul(2).mul(width))).normalize();

    const viewDir = cameraViewMatrix.mul(vec4(worldDir, 0)).xyz;
    const clip = cameraProjectionMatrix.mul(vec4(viewDir, 1));
    return select(viewDir.z.lessThan(-0.001), vec4(clip.xy, float(0), clip.w), vec4(0, 0, -2, 1));
  })();

  material.colorNode = Fn(() => {
    const orig = attribute("aCometOrigin", "vec4");
    const style = attribute("aCometStyle", "vec4");
    const u = uv().x; // 0 at coma -> 1 at tail tip
    const v = uv().y.mul(2).sub(1); // -1..1 across tail width

    const radial = exp(v.mul(v).mul(-5.5));
    const head = exp(u.mul(u).mul(-42)).mul(exp(v.mul(v).mul(-12)));
    const tailFade = pow(clamp(float(1).sub(u), 0, 1), 1.8).mul(smoothstep(0.0, 0.06, u));
    const shape = radial.mul(tailFade).mul(0.55).add(head.mul(1.2));

    const dip = select(
      sky.sphereRadius.greaterThan(0),
      max(sky.eyeAltitude, 0).mul(2).div(max(sky.sphereRadius, 1)).sqrt().negate(),
      float(-0.02),
    );
    const above = smoothstep(dip.sub(0.01), dip.add(0.02), orig.y);
    const trans = skyTransmittance(sky, orig.xyz);
    const darkSky = smoothstep(0.16, 0.006, sky.skyBrightness.mul(sky.atmosphereScale));

    return vec4(style.rgb.mul(style.w).mul(shape).mul(trans).mul(darkSky).mul(above), 1);
  })();

  const mesh = new Mesh(geom as unknown as BufferGeometry, material);
  mesh.frustumCulled = false;
  mesh.matrixAutoUpdate = false;
  mesh.renderOrder = -10;
  parent.add(mesh);

  let lastComets: readonly CelestialComet[] | undefined;

  return {
    update(comets: readonly CelestialComet[] | undefined) {
      if (comets === lastComets) return;
      lastComets = comets;
      if (!comets || comets.length === 0) {
        geom.instanceCount = 0;
        mesh.visible = false;
        return;
      }
      const n = Math.min(MaxComets, comets.length);
      let cursor = 0;
      for (let i = 0; i < n; i++) {
        const c = comets[i];
        const flux = Math.min(2.4, Math.pow(10, -0.4 * (c.magnitude - 1.0)) * 0.45);
        if (flux < 0.002) continue;
        // 1. Straight pale-blue CO+ ion tail (narrow, long, straight away from Sun).
        originData.set([c.dir[0], c.dir[1], c.dir[2], c.tailRad * 1.15], cursor * 4);
        axisData.set([c.ionTail[0], c.ionTail[1], c.ionTail[2], c.tailRad * 0.07], cursor * 4);
        styleData.set([0.46, 0.76, 1.0, flux * 0.95], cursor * 4);
        cursor++;

        // 2. Curved warm-ivory dust tail (wider, lagging along orbit).
        originData.set([c.dir[0], c.dir[1], c.dir[2], c.tailRad * 0.82], cursor * 4);
        axisData.set([c.dustTail[0], c.dustTail[1], c.dustTail[2], c.tailRad * 0.16], cursor * 4);
        styleData.set([1.0, 0.92, 0.78, flux * 0.80], cursor * 4);
        cursor++;

        // 3. Greenish-white C2 coma glow right at the head.
        originData.set([c.dir[0], c.dir[1], c.dir[2], c.tailRad * 0.12], cursor * 4);
        axisData.set([c.ionTail[0], c.ionTail[1], c.ionTail[2], c.tailRad * 0.10], cursor * 4);
        styleData.set([0.75, 1.0, 0.92, flux * 1.35], cursor * 4);
        cursor++;
      }
      geom.instanceCount = cursor;
      mesh.visible = cursor > 0;
      if (cursor > 0) {
        originAttr.needsUpdate = true;
        axisAttr.needsUpdate = true;
        styleAttr.needsUpdate = true;
      }
    },
    dispose() {
      parent.remove(mesh);
      base.dispose();
      geom.dispose();
      material.dispose();
    },
  };
}
