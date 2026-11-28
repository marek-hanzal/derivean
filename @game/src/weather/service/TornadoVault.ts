// Cohesive Supercell Tornado state & 2,800-particle 3D swirling debris/spray vortex (~135 lines):
// Exposes live GPU uniforms (`nodes`) to BOTH CloudPass (exact depth-occluded 3D volumetric funnel + wall cloud)
// and marchNode (real 6.5 km cyclonic swirling of the overhead volumetric cloud deck!), while rendering
// 2,800 violent 3D orbiting debris chunks, billowing ground dust plumes & spray ribbons around the touchdown zone.
import {
  InstancedBufferAttribute, InstancedBufferGeometry, Mesh, MeshBasicNodeMaterial,
  type Object3D, PlaneGeometry, Vector3, Vector4,
} from "three/webgpu";
import {
  attribute, cameraPosition, cos, cross, dot, exp, float, fract, max, mix, normalize,
  positionGeometry, positionWorld, pow, sin, smoothstep, uniform, uv, varying, vec3,
} from "three/tsl";
import type { StormFrame } from "../../../contract/GameBridge";
import { airFade } from "../../sky/fn/aerial";
import type { SkyNodes } from "../../sky/type/SkyNodes";

const DebrisCount = 2800;
const BoundR = 460;
const FunnelHeight = 1750;

export function createTornadoVault(parent: Object3D, sky: SkyNodes) {
  const basePos = uniform(new Vector3());
  const funnelMeta = uniform(new Vector4(BoundR, FunnelHeight, 0.075, 0));
  const spinMeta = uniform(new Vector4(0, 1, 0, 0.3));
  // x = touchdown (0..1 condensation descent from wall cloud), y = ropeOut (0..1 late thinning/bend/dissipation), z = groundContact, w = 0
  const lifeMeta = uniform(new Vector4(1, 0, 1, 0));
  // For marchNode: x = torRenderX, y = timeSec, z = torRenderZ, w = strength * spinSign
  const cloudVortex = uniform(new Vector4(0, 0, 0, 0));

  // Orbiting 3D debris / earth chunks / dust plumes / spray ribbons spiraling violently around the funnel!
  const quad = new PlaneGeometry(1, 1);
  const debrisGeom = new InstancedBufferGeometry();
  debrisGeom.index = quad.index;
  debrisGeom.setAttribute("position", quad.getAttribute("position"));
  debrisGeom.setAttribute("uv", quad.getAttribute("uv"));
  debrisGeom.setAttribute("aDebris", new InstancedBufferAttribute(
    Float32Array.from({ length: DebrisCount * 4 }, () => Math.random()), 4,
  ));
  debrisGeom.instanceCount = DebrisCount;

  const debrisMat = new MeshBasicNodeMaterial({ transparent: true, depthWrite: false, fog: false });
  const dSeed = attribute("aDebris", "vec4");
  const tSec = spinMeta.x;
  const spinS = spinMeta.y;
  const hFrac = fract(dSeed.y.add(tSec.mul(float(0.11).add(dSeed.z.mul(0.12)))));
  // Concentrate 75% of debris low in the roaring ground-contact skirt & mid-trunk, with ribbons whipping up to 68% height.
  const hEff = pow(hFrac, float(1.45)).mul(0.68);
  const yLocal = hEff.mul(FunnelHeight);

  // Match the exact flexing S-curve spine from tornadoMarch.ts so debris hugs the twisting funnel!
  const ropeFlex = float(1.0).add(lifeMeta.y.mul(0.95));
  const bend = sin(hEff.mul(3.14159)).mul(float(0.28).add(hEff.mul(0.72))).mul(ropeFlex);
  const sxD = sin(tSec.mul(0.42).add(hEff.mul(4.4))).mul(BoundR * 0.19).mul(bend);
  const szD = cos(tSec.mul(0.37).add(hEff.mul(3.9)).add(1.2)).mul(BoundR * 0.19).mul(bend);
  const orbitR = mix(funnelMeta.z.mul(BoundR).mul(1.35), float(BoundR * 0.42), pow(hEff, float(0.78)))
    .add(exp(hEff.mul(-7.5)).mul(135.0))
    .mul(float(0.55).add(dSeed.w.mul(0.95)));

  // Cyclonic orbital velocity matching volumetric funnel rotation (-ang in +X=East, +Z=South).
  const theta = dSeed.x.mul(6.283185).sub(spinS.mul(tSec.mul(float(4.6).sub(hEff.mul(2.4))).add(hEff.mul(10.5))));
  const centerLocal = vec3(sxD.add(cos(theta).mul(orbitR)), yLocal, szD.add(sin(theta).mul(orbitR)));
  const worldCenter = basePos.add(centerLocal);
  const toEyeD = normalize(cameraPosition.sub(worldCenter).add(vec3(0, 1e-4, 0)));
  const rightD = normalize(cross(vec3(0, 1, 0), toEyeD).add(vec3(1e-4, 0, 0)));
  const upD = normalize(cross(toEyeD, rightD));

  // Mix of crisp dark debris chunks & larger billowing ground-dust / mist puffs.
  const isChunk = dSeed.z.greaterThan(0.62);
  const pSize = isChunk.select(
    mix(float(1.8), float(4.8), dSeed.w),
    mix(float(9.0), float(28.0), dSeed.w).mul(float(0.65).add(exp(hEff.mul(-5.0)).mul(0.9))),
  );
  debrisMat.positionNode = centerLocal.add(rightD.mul(positionGeometry.x.mul(pSize))).add(upD.mul(positionGeometry.y.mul(pSize)));

  const dUv = uv().mul(2).sub(1);
  const r2 = dot(dUv, dUv);
  const vChunk = varying(dSeed.z);
  const dH = varying(hEff);
  const softPuff = exp(r2.mul(-3.6)).mul(smoothstep(1.0, 0.2, r2));
  const crispChunk = smoothstep(0.65, 0.25, r2);
  const dShape = vChunk.greaterThan(0.62).select(crispChunk, softPuff);
  const dDust = smoothstep(0.28, 0.0, dH);
  const dCol = vChunk.greaterThan(0.62).select(
    vec3(0.08, 0.07, 0.06),
    mix(vec3(0.18, 0.21, 0.25), vec3(0.46, 0.32, 0.19), dDust.mul(float(0.62).add(spinMeta.w.mul(0.38)))),
  );
  const directPass = sky.airVeil.w.mul(0.82).oneMinus();
  const dLit = dCol.mul(
    sky.skyLight.rgb.mul(0.88).add(sky.sunLight.rgb.mul(0.65).mul(directPass)).div(Math.PI)
      .add(vec3(0.72, 0.86, 1.45).mul(spinMeta.z.mul(0.45))),
  );
  debrisMat.colorNode = airFade(sky, dLit, positionWorld.sub(cameraPosition));
  const baseAlpha = vChunk.greaterThan(0.62).select(float(0.72), float(0.42));
  debrisMat.opacityNode = dShape.mul(funnelMeta.w).mul(lifeMeta.z).mul(smoothstep(0.0, 0.03, dH)).mul(smoothstep(0.68, 0.35, dH)).mul(baseAlpha);

  const debrisMesh = new Mesh(debrisGeom, debrisMat);
  debrisMesh.frustumCulled = false;
  debrisMesh.renderOrder = 2;
  debrisMesh.visible = false;
  parent.add(debrisMesh);

  const inv2R = sky.sphereRadius.value > 1000 ? 0.5 / sky.sphereRadius.value : 0;

  return {
    nodes: { basePos, funnelMeta, spinMeta, lifeMeta, cloudVortex },
    update(
      storm: StormFrame | undefined,
      eye: Vector3,
      origin: Vector3,
      seconds: number,
      shown: boolean,
      lightningFlash: number,
    ) {
      const strength = shown && storm ? storm.tornadoStrength : 0;
      if (strength <= 0.015 || !storm) {
        funnelMeta.value.w = 0;
        lifeMeta.value.set(0, 0, 0, 0);
        cloudVortex.value.w = 0;
        debrisMesh.visible = false;
        return;
      }
      const rx = storm.tornadoPos[0] - origin.x;
      const rz = storm.tornadoPos[2] - origin.z;
      const dx = storm.tornadoPos[0] - eye.x;
      const dz = storm.tornadoPos[2] - eye.z;
      const distSq = dx * dx + dz * dz;
      if (distSq > 20000 * 20000) {
        funnelMeta.value.w = 0;
        lifeMeta.value.set(0, 0, 0, 0);
        cloudVortex.value.w = 0;
        debrisMesh.visible = false;
        return;
      }
      const ry = (storm.tornadoPos[1] - origin.y) - distSq * inv2R - 10;
      const spinSign = storm.vorticity >= 0 ? 1 : -1;
      const touchdown = storm.tornadoTouchdown ?? 1;
      const ropeOut = storm.tornadoRopeOut ?? 0;
      const groundContact = Math.max(0, Math.min(1, (touchdown - 0.55) / 0.40)) * Math.max(0, 1 - Math.max(0, (ropeOut - 0.20) / 0.65));
      basePos.value.set(rx, ry, rz);
      debrisMesh.position.set(rx, ry, rz);
      debrisMesh.updateMatrix();
      funnelMeta.value.set(BoundR, FunnelHeight, Math.max(0.032, Math.min(0.14, storm.tornadoRadius / BoundR)), strength);
      spinMeta.value.set(seconds, spinSign, lightningFlash, Math.max(0.28, storm.dustStorm));
      lifeMeta.value.set(touchdown, ropeOut, groundContact, 0);
      cloudVortex.value.set(rx, seconds, rz, strength * spinSign);
      debrisMesh.visible = groundContact > 0.02;
    },
    dispose() {
      parent.remove(debrisMesh);
      debrisGeom.dispose();
      quad.dispose();
      debrisMat.dispose();
    },
  };
}

export type TornadoNodes = ReturnType<typeof createTornadoVault>["nodes"];
