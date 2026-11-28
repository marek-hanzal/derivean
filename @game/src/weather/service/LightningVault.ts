// Cohesive procedural 3D branching Lichtenberg lightning vault (~262 lines):
// Generates fractal cloud-to-ground bolts + intra-cloud sheet flashes from live C++ storm electrical activity,
// renders glowing HDR plasma trunks & forked branches via instanced camera-aligned segments, and returns
// physical transient sky-light & cloud/fog flash pulses so every strike genuinely lights the world & shadows.
import {
  AdditiveBlending, DoubleSide, InstancedBufferAttribute, InstancedBufferGeometry, Mesh, MeshBasicNodeMaterial,
  type Object3D, PlaneGeometry, Vector3,
} from "three/webgpu";
import {
  Fn, abs, attribute, cameraPosition, cameraProjectionMatrix, cameraViewMatrix, cross, exp, float, max, mix,
  normalize, positionLocal, pow, smoothstep, uv, varying, vec3, vec4,
} from "three/tsl";
import type { StormFrame } from "../../../contract/GameBridge";
import type { TransientSkyLight } from "../../sky/service/Daylight";
import type { SkyNodes } from "../../sky/type/SkyNodes";

const MaxSegments = 320;
const MaxBolts = 1;

interface BoltSeg {
  ax: number; ay: number; az: number;
  bx: number; by: number; bz: number;
  width: number;
  glow: number;
}

interface ActiveBolt {
  segments: BoltSeg[];
  skyDir: [number, number, number];
  // World-space 3D midpoint of the discharge (for localized radial cloud lighting in marchNode!).
  midWorld: [number, number, number];
  age: number;
  duration: number;
  strokes: number;
  sheetOnly: boolean;
  strength: number;
}

export interface LightningOutput {
  // Brightest active flash as a physical TransientSkyLight (drives terrain lighting + momentary shadows!).
  transient?: TransientSkyLight;
  // 0..1.5 volumetric fog & rain glint flash pulse.
  fogFlash: number;
  // [renderX, renderY, renderZ, strength] 3D point-light flash center for localized radial cloud illumination!
  cloudFlashPos: readonly [number, number, number, number];
}

// Deterministic fast PRNG for clean fractal branching.
function nextRand(state: { s: number }) {
  state.s = (state.s * 1664525 + 1013904223) >>> 0;
  return state.s / 4294967296;
}

function buildFractalBolt(
  top: [number, number, number],
  bot: [number, number, number],
  rng: { s: number },
): BoltSeg[] {
  const out: BoltSeg[] = [];
  const subdivide = (
    ax: number, ay: number, az: number,
    bx: number, by: number, bz: number,
    depth: number,
    jitter: number,
    width: number,
    glow: number,
    branchBudget: number,
  ) => {
    if (out.length >= MaxSegments / MaxBolts) return;
    if (depth <= 0) {
      out.push({ ax, ay, az, bx, by, bz, width, glow });
      return;
    }
    const mx = (ax + bx) * 0.5 + (nextRand(rng) - 0.5) * jitter;
    const my = (ay + by) * 0.5 + (nextRand(rng) - 0.5) * jitter * 0.28;
    const mz = (az + bz) * 0.5 + (nextRand(rng) - 0.5) * jitter;
    subdivide(ax, ay, az, mx, my, mz, depth - 1, jitter * 0.56, width, glow, branchBudget);
    subdivide(mx, my, mz, bx, by, bz, depth - 1, jitter * 0.56, width * 0.94, glow, branchBudget);

    // Forked side branches peeling downward and outward from major kinks.
    if (branchBudget > 0 && depth >= 2 && nextRand(rng) < 0.42) {
      const dx = bx - ax;
      const dy = by - ay;
      const dz = bz - az;
      const len = Math.hypot(dx, dy, dz);
      const ang = nextRand(rng) * Math.PI * 2;
      const reach = len * (0.45 + nextRand(rng) * 0.45);
      const ex = mx + Math.cos(ang) * reach * 0.65;
      const ey = my - Math.abs(dy) * (0.55 + nextRand(rng) * 0.35);
      const ez = mz + Math.sin(ang) * reach * 0.65;
      subdivide(mx, my, mz, ex, ey, ez, Math.max(1, depth - 2), jitter * 0.45, width * 0.55, glow * 0.55, branchBudget - 1);
    }
  };

  subdivide(top[0], top[1], top[2], bot[0], bot[1], bot[2], 4, 210, 4.2, 1.0, 2);
  return out;
}

export function createLightningVault(parent: Object3D, sky: SkyNodes) {
  const base = new PlaneGeometry(1, 1);
  const geom = new InstancedBufferGeometry();
  geom.index = base.index;
  geom.attributes.position = base.attributes.position;
  geom.attributes.uv = base.attributes.uv;
  geom.instanceCount = 0;

  const segA = new Float32Array(MaxSegments * 4); // xyz = world render start, w = halfWidth
  const segB = new Float32Array(MaxSegments * 4); // xyz = world render end,   w = brightness
  const attrA = new InstancedBufferAttribute(segA, 4);
  const attrB = new InstancedBufferAttribute(segB, 4);
  geom.setAttribute("aBoltA", attrA);
  geom.setAttribute("aBoltB", attrB);

  const material = new MeshBasicNodeMaterial({
    side: DoubleSide,
    transparent: true,
    depthTest: true,
    depthWrite: false,
    blending: AdditiveBlending,
    fog: false,
  });

  const boltGlow = varying(attribute("aBoltB", "vec4").w);

  material.vertexNode = Fn(() => {
    const a = attribute("aBoltA", "vec4");
    const b = attribute("aBoltB", "vec4");
    // Slight 2% longitudinal overlap closes bends cleanly with zero notched gaps between fractal segments.
    const tAlong = positionLocal.y.mul(1.04).add(0.5);
    const p = mix(a.xyz, b.xyz, tAlong);
    const tangent = normalize(b.xyz.sub(a.xyz).add(vec3(0, 1e-4, 0)));
    const toCam = normalize(cameraPosition.sub(p).add(vec3(0, 1e-4, 0)));
    const side = normalize(cross(tangent, toCam).add(vec3(1e-4, 0, 0)));
    // Scale angular thickness subtly with distance so bolts 3 km away stay crisp glowing filaments.
    const dist = max(cameraPosition.distance(p), float(80));
    const w = max(a.w, dist.mul(0.0022)).mul(float(2.2));
    const worldPos = p.add(side.mul(positionLocal.x.mul(w)));
    return cameraProjectionMatrix.mul(cameraViewMatrix.mul(vec4(worldPos, 1)));
  })();

  material.colorNode = Fn(() => {
    const q = uv();
    const across = abs(q.x.mul(2).sub(1)); // 0 at center -> 1 at edge
    const core = exp(across.mul(across).mul(-24.0));
    const halo = pow(max(float(0), float(1).sub(across)), float(2.4)).mul(0.55);
    const col = mix(vec3(0.52, 0.68, 1.45), vec3(1.15, 1.25, 1.65), core);
    return col.mul(core.mul(16.0).add(halo.mul(3.4))).mul(boltGlow);
  })();

  material.opacityNode = float(1);

  const mesh = new Mesh(geom, material);
  mesh.frustumCulled = false;
  mesh.renderOrder = 3;
  mesh.visible = false;
  parent.add(mesh);

  const bolts: ActiveBolt[] = [];
  const tmpSky = new Vector3();
  const rng = { s: 0x51a7c3d1 };
  let cooldown = 4.5;
  const inv2R = sky.sphereRadius.value > 1000 ? 0.5 / sky.sphereRadius.value : 0;

  return {
    forget() {
      bolts.length = 0;
      geom.instanceCount = 0;
      mesh.visible = false;
    },
    update(
      storm: StormFrame | undefined,
      eye: Vector3,
      origin: Vector3,
      groundY: number | null,
      dt: number,
      shown: boolean,
    ): LightningOutput {
      const rate = shown && storm ? storm.lightningRate : 0;
      if (rate > 0.08 && bolts.length < MaxBolts) {
        // Real wall-clock cadence: 4.5-12 s between strikes in severe supercells/hurricanes, 10-25 s in ordinary storms.
        cooldown -= dt;
        if (cooldown <= 0) {
          const minGap = 4.5 + (1 - rate) * 6.5;
          const maxGap = 12.0 + (1 - rate) * 14.0;
          cooldown = minGap + nextRand(rng) * (maxGap - minGap);
          const sheetOnly = nextRand(rng) < 0.45;
          const dist = 420 + nextRand(rng) * 3400;
          const az = nextRand(rng) * Math.PI * 2;
          const dx = Math.cos(az) * dist;
          const dz = Math.sin(az) * dist;
          const baseGround = groundY ?? eye.y;
          const drop = dist * dist * inv2R;
          const bx = eye.x + dx;
          const bz = eye.z + dz;
          const botY = baseGround - drop - 15;
          const topY = botY + 950 + nextRand(rng) * 950;
          const topX = bx + (nextRand(rng) - 0.5) * 380;
          const topZ = bz + (nextRand(rng) - 0.5) * 380;
          tmpSky.set(dx, Math.max(420, (topY + botY) * 0.5 - eye.y), dz).normalize();
          bolts.push({
            segments: sheetOnly ? [] : buildFractalBolt([topX, topY, topZ], [bx, botY, bz], rng),
            skyDir: [tmpSky.x, tmpSky.y, tmpSky.z],
            midWorld: [(bx + topX) * 0.5, topY - 120, (bz + topZ) * 0.5],
            age: 0,
            duration: 0.34 + nextRand(rng) * 0.18,
            strokes: nextRand(rng) < 0.45 ? 2 : 1,
            sheetOnly,
            strength: (sheetOnly ? 0.50 : 0.72) + nextRand(rng) * 0.35,
          });
        }
      }

      let count = 0;
      let peakFlash = 0;
      let holdFloor = 0;
      let bestBolt: ActiveBolt | undefined;

      for (let i = bolts.length - 1; i >= 0; i--) {
        const bolt = bolts[i];
        bolt.age += dt;
        if (bolt.age >= bolt.duration) {
          bolts.splice(i, 1);
          continue;
        }
        const u = bolt.age / bolt.duration;
        // Smooth single primary flash + optional gentle afterglow roll (zero rapid 10+ Hz strobe flickering!).
        const rise = Math.min(1, u / 0.08);
        const primary = rise * Math.exp(-u * 4.4);
        const afterglow = bolt.strokes > 1 ? 0.28 * Math.exp(-Math.pow((u - 0.34) / 0.16, 2)) : 0;
        const pulse = Math.min(1, primary + afterglow) * (1 - u * 0.35);
        const flash = pulse * bolt.strength;
        // Smooth hold floor keeps transient sky direction locked across decay without shadow thrashing.
        const hold = Math.max(flash, (1 - u) * 0.14 * bolt.strength);
        if (hold > holdFloor) {
          holdFloor = hold;
          bestBolt = bolt;
        }
        if (flash > peakFlash) peakFlash = flash;
        if (!bolt.sheetOnly && flash > 0.02) {
          for (const seg of bolt.segments) {
            if (count >= MaxSegments) break;
            const o = count * 4;
            segA[o + 0] = seg.ax - origin.x; segA[o + 1] = seg.ay - origin.y; segA[o + 2] = seg.az - origin.z; segA[o + 3] = seg.width;
            segB[o + 0] = seg.bx - origin.x; segB[o + 1] = seg.by - origin.y; segB[o + 2] = seg.bz - origin.z; segB[o + 3] = seg.glow * flash;
            count++;
          }
        }
      }

      geom.instanceCount = count;
      mesh.visible = shown && count > 0;
      if (count > 0) {
        attrA.needsUpdate = true;
        attrB.needsUpdate = true;
      }

      const transient: TransientSkyLight | undefined = bestBolt && holdFloor > 0.08
        ? {
            dir: bestBolt.skyDir,
            // Apparent magnitude -13.5..-16.2 illuminates storm landscapes organically without blinding whiteout.
            magnitude: -13.5 - Math.min(2.7, peakFlash * 2.2),
            color: [0.76, 0.88, 1.0],
          }
        : undefined;

      return {
        transient,
        fogFlash: peakFlash * 0.45,
        cloudFlashPos: bestBolt && peakFlash > 0.02
          ? [
              bestBolt.midWorld[0] - origin.x,
              bestBolt.midWorld[1] - origin.y,
              bestBolt.midWorld[2] - origin.z,
              Math.min(1.45, peakFlash * 1.25),
            ]
          : [0, 0, 0, 0],
      };
    },
    dispose() {
      parent.remove(mesh);
      geom.dispose();
      base.dispose();
      material.dispose();
    },
  };
}
