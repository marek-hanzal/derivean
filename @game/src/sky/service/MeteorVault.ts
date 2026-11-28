import {
  AdditiveBlending, BufferGeometry, DoubleSide, InstancedBufferAttribute, InstancedBufferGeometry, LessEqualDepth, Mesh,
  MeshBasicNodeMaterial, type Object3D, PlaneGeometry, Vector3,
} from "three/webgpu";
import {
  Fn, attribute, cameraProjectionMatrix, cameraViewMatrix, clamp, exp, float, length, max,
  positionLocal, select, smoothstep, uv, vec3, vec4,
} from "three/tsl";
import type { CelestialFrame, Point } from "../../../contract/GameBridge";
import { skyTransmittance } from "../fn/radiance";
import type { TransientSkyLight } from "./Daylight";
import type { SkyNodes } from "../type/SkyNodes";

const MaxMeteors = 24;

interface ActiveMeteor {
  // Unit sky directions (ENU) for streak start and end (ablation path 80-120 km up).
  start: Vector3;
  end: Vector3;
  age: number;
  duration: number;
  magnitude: number;
  color: [number, number, number];
}

// Statistical annual meteor showers (IMO calendar from S2 meanSunLongitude) + sporadic background rising after
// midnight (toward Earth's orbital apex) + occasional bright fireballs (mag -4..-11) that illuminate the ground
// under the unified sky-light rule.
export function createMeteorVault(parent: Object3D, sky: SkyNodes) {
  const base = new PlaneGeometry(1, 1);
  const geom = new InstancedBufferGeometry();
  geom.index = base.index;
  geom.attributes.position = base.attributes.position;
  geom.attributes.uv = base.attributes.uv;
  geom.instanceCount = 0;

  const startData = new Float32Array(MaxMeteors * 4); // xyz = current tail ENU dir, w = angular half-width
  const endData = new Float32Array(MaxMeteors * 4);   // xyz = current head ENU dir, w = brightness
  const colorData = new Float32Array(MaxMeteors * 4); // rgb = ablation colour, w = head glow

  const startAttr = new InstancedBufferAttribute(startData, 4);
  const endAttr = new InstancedBufferAttribute(endData, 4);
  const colorAttr = new InstancedBufferAttribute(colorData, 4);
  geom.setAttribute("aMetStart", startAttr);
  geom.setAttribute("aMetEnd", endAttr);
  geom.setAttribute("aMetColor", colorAttr);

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
    const s = attribute("aMetStart", "vec4");
    const e = attribute("aMetEnd", "vec4");
    const q = positionLocal.xy; // [-0.5, 0.5]
    const t = q.x.add(0.5); // 0 = tail, 1 = bright ablation head
    const dir = s.xyz.mul(float(1).sub(t)).add(e.xyz.mul(t)).normalize();
    const travel = e.xyz.sub(s.xyz);
    const rawSide = travel.cross(dir);
    const side = rawSide.div(max(length(rawSide), 1e-5));
    const width = s.w.mul(float(0.35).add(t.mul(0.85)));
    const worldDir = dir.add(side.mul(q.y.mul(2).mul(width))).normalize();

    const viewDir = cameraViewMatrix.mul(vec4(worldDir, 0)).xyz;
    const clip = cameraProjectionMatrix.mul(vec4(viewDir, 1));
    return select(viewDir.z.lessThan(-0.001), vec4(clip.xy, float(0), clip.w), vec4(0, 0, -2, 1));
  })();

  material.colorNode = Fn(() => {
    const e = attribute("aMetEnd", "vec4");
    const col = attribute("aMetColor", "vec4");
    const u = uv().x; // 0 = wake, 1 = leading ablation head
    const v = uv().y.mul(2).sub(1);
    const crossProf = exp(v.mul(v).mul(-9.0));
    const wake = smoothstep(0.0, 0.72, u).mul(smoothstep(1.0, 0.92, u));
    const head = exp(u.sub(0.92).mul(u.sub(0.92)).mul(-110)).mul(col.w);
    const trans = skyTransmittance(sky, e.xyz);
    return vec4(col.rgb.mul(e.w).mul(crossProf).mul(wake.add(head)).mul(trans), 1);
  })();

  const mesh = new Mesh(geom as unknown as BufferGeometry, material);
  mesh.frustumCulled = false;
  mesh.matrixAutoUpdate = false;
  mesh.renderOrder = -8;
  parent.add(mesh);

  const active: ActiveMeteor[] = [];
  const tmp1 = new Vector3();
  const tmp2 = new Vector3();
  const tmp3 = new Vector3();

  // Sample meteor visual magnitude from IMO population index r (P(m) ~ r^m) with occasional bright fireballs.
  function sampleMagnitude(popIndex: number): number {
    const u = Math.random();
    // Rare ~1.2% fireball tail down to magnitude -11!
    if (u < 0.012) return -4.0 - Math.pow(Math.random(), 2.2) * 7.5;
    // Standard geometric distribution anchored at mag 5.5 down to -3.5.
    const r = Math.max(1.8, Math.min(3.5, popIndex));
    const shift = Math.log(Math.max(1e-5, Math.random())) / Math.log(r);
    return Math.max(-3.5, Math.min(5.5, 5.2 + shift));
  }

  function spawnMeteor(radiant: Point, speedKmS: number, popIndex: number) {
    if (active.length >= MaxMeteors) return;
    // Pick a random sky point 15°..75° away from the radiant, above the horizon (85..115 km altitude).
    tmp1.set(...radiant).normalize();
    let tries = 0;
    do {
      const az = Math.random() * Math.PI * 2;
      const sinEl = 0.14 + Math.random() * 0.82;
      const cosEl = Math.sqrt(1 - sinEl * sinEl);
      tmp2.set(Math.cos(az) * cosEl, sinEl, Math.sin(az) * cosEl);
      tries++;
    } while (Math.abs(tmp2.dot(tmp1)) > 0.94 && tries < 6);

    // Direction of travel on the sky sphere radiates directly AWAY from the radiant!
    tmp3.copy(tmp2).addScaledVector(tmp1, -tmp2.dot(tmp1));
    if (tmp3.lengthSq() < 1e-4) return;
    tmp3.normalize();

    const duration = Math.max(0.18, Math.min(1.4, (28 / Math.max(12, speedKmS)) * (0.65 + Math.random() * 0.7)));
    const arcRad = Math.min(0.42, (speedKmS * duration) / 145) * (0.55 + Math.random() * 0.6);
    const start = tmp2.clone();
    const end = tmp2.clone().addScaledVector(tmp3, arcRad).normalize();
    if (end.y < 0.04) return;

    const magnitude = sampleMagnitude(popIndex);
    // Fast meteors (>50 km/s, e.g. Perseids/Leonids/Orionids) show green [O I] 557.7 nm glow; slower ones warm sodium/iron.
    const fast = Math.max(0, Math.min(1, (speedKmS - 25) / 40));
    const color: [number, number, number] = magnitude < -4
      ? [0.78, 1.0, 0.88] // brilliant blue-green bolide plasma
      : [0.85 + 0.15 * (1 - fast), 0.95 + 0.05 * fast, 0.72 + 0.28 * fast];

    active.push({ start, end, age: 0, duration, magnitude, color });
  }

  return {
    // Advances statistical meteor arrivals & returns the brightest active fireball (if any) for unified ground lighting.
    update(celestial: CelestialFrame | undefined, dt: number): TransientSkyLight | undefined {
      const stepDt = Math.max(0, Math.min(0.1, dt));
      // Meteors burn up inside Earth's mesosphere (80-120 km), visible at night / dark twilight.
      const skyBright = sky.skyBrightness.value * sky.atmosphereScale.value;
      const darkFactor = Math.max(0, Math.min(1, (0.28 - skyBright) / 0.24));

      if (celestial && stepDt > 0 && darkFactor > 0.05) {
        // 1. Annual IMO meteor showers scaled by radiant elevation sin(h_R) and dark-sky limiting magnitude.
        for (const sh of celestial.showers) {
          const sinH = Math.max(0, sh.radiant[1]);
          if (sinH < 0.04) continue;
          const ratePerSec = (sh.zhr * sinH * darkFactor) / 3600;
          if (Math.random() < ratePerSec * stepDt) spawnMeteor(sh.radiant, sh.speedKmS, sh.popIndex);
        }
        // 2. Sporadic background: ~10/hr base, rising toward ~22/hr after midnight when Earth's orbital apex is high!
        const apexBoost = 1 + 1.2 * Math.max(0, celestial.earthApex[1]);
        const sporadicPerSec = (12 * apexBoost * darkFactor) / 3600;
        if (Math.random() < sporadicPerSec * stepDt) {
          // Random anti-apex-biased radiant in the upper hemisphere.
          const az = Math.random() * Math.PI * 2;
          const el = 0.2 + Math.random() * 0.75;
          const rad: Point = [
            Math.cos(az) * Math.sqrt(1 - el * el) * 0.6 + celestial.earthApex[0] * 0.4,
            el * 0.6 + Math.max(0, celestial.earthApex[1]) * 0.4,
            Math.sin(az) * Math.sqrt(1 - el * el) * 0.6 + celestial.earthApex[2] * 0.4,
          ];
          spawnMeteor(rad, 20 + Math.random() * 42, 2.8);
        }
      }

      let cursor = 0;
      let brightest: TransientSkyLight | undefined;
      for (let i = active.length - 1; i >= 0; i--) {
        const m = active[i];
        m.age += stepDt;
        if (m.age >= m.duration) {
          active.splice(i, 1);
          continue;
        }
        const frac = m.age / m.duration;
        // Head races from 0 -> 1; ionized wake trails behind by ~35% of the arc.
        const headT = frac;
        const tailT = Math.max(0, frac - 0.38);
        const envelope = Math.sin(frac * Math.PI) * (0.7 + 0.3 * Math.sin(frac * Math.PI * 3));
        const instMag = m.magnitude - 2.5 * Math.log10(Math.max(0.05, envelope));

        // Faint meteors hide in moonlight/twilight through the exact same sky brightness as the stars.
        const flux = Math.pow(10, -0.4 * instMag);
        if (flux * 120 < skyBright * 14) continue;

        tmp1.copy(m.start).lerp(m.end, tailT).normalize();
        tmp2.copy(m.start).lerp(m.end, headT).normalize();

        const widthRad = instMag < -4 ? 0.0042 : 0.0017;
        const visualGain = Math.min(8.0, Math.pow(flux * 180, 0.5) * 0.42);
        startData.set([tmp1.x, tmp1.y, tmp1.z, widthRad], cursor * 4);
        endData.set([tmp2.x, tmp2.y, tmp2.z, visualGain], cursor * 4);
        colorData.set([m.color[0], m.color[1], m.color[2], instMag < -3 ? 2.4 : 1.1], cursor * 4);
        cursor++;

        // Fireballs brighter than mag -4.5 enter the unified sky-light rule and illuminate the ground!
        if (instMag < -4.5 && (!brightest || instMag < brightest.magnitude)) {
          brightest = { dir: [tmp2.x, tmp2.y, tmp2.z], magnitude: instMag, color: m.color };
        }
      }

      geom.instanceCount = cursor;
      mesh.visible = cursor > 0;
      if (cursor > 0) {
        startAttr.needsUpdate = true;
        endAttr.needsUpdate = true;
        colorAttr.needsUpdate = true;
      }
      return brightest;
    },
    dispose() {
      parent.remove(mesh);
      base.dispose();
      geom.dispose();
      material.dispose();
    },
  };
}
