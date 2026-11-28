import { MeshBasicNodeMaterial, type Node, Vector3 } from "three/webgpu";
import {
  abs, attribute, cameraPosition, cos, cross, dot, exp, float, fract, length, max, min, mix, normalize, positionGeometry, pow, sin,
  smoothstep, uniform, uv, varying, vec3,
} from "three/tsl";
import { flashlightIrradiance } from "../../sky/fn/flashlight";
import type { SkyNodes } from "../../sky/type/SkyNodes";
import type { Fall } from "../constant/fall";

// Procedurally shaded atmospheric precipitation & wind-borne particles (zero flat rectangular bars!):
// - Rain: soft 2D Gaussian teardrop streaks with per-drop speed/gust turbulence, backlit solar Mie glint & flash response.
// - Snow: soft radial crystalline flakes drifting with sinusoidal eddy sway.
// - DustStorm: warm terracotta/ochre swirling sand & dust wisps whipping horizontally across desert haboobs.
export function fallMaterial(fall: Fall, sky: SkyNodes) {
  const material = new MeshBasicNodeMaterial({ transparent: true, depthWrite: false, fog: false });
  const eyeInBox = uniform(new Vector3());
  const fallen = uniform(new Vector3());
  const velocity = uniform(new Vector3(0, -fall.speed, 0));
  const seconds = uniform(0);
  const intensity = uniform(0);
  const flashBoost = uniform(0);

  const seed = attribute("seed", "vec3") as Node<"vec3">;
  const box = fall.box;
  // Wrap smoothly mod-1 in the wrapping box (never multiply wrapped `fallen` by non-integer speedVar,
  // which would cause synchronized periodic particle teleports!). Organic variation comes from gust phases & size.
  const centre = fract(seed.add(fallen).sub(eyeInBox)).sub(0.5).mul(box).toVar();
  const gustPhase = seconds.mul(fall.style === 3 ? 3.2 : 1.7).add(seed.x.mul(37.0)).add(seed.y.mul(53.0));
  const gustAmt = float(fall.sway).mul(float(0.65).add(intensity.mul(0.85)));
  const swayedX = centre.x.add(sin(gustPhase).mul(gustAmt));
  const swayedZ = centre.z.add(cos(gustPhase.mul(0.87).add(seed.z.mul(19.0))).mul(gustAmt));
  const swayedY = centre.y.add(fall.style === 3 ? sin(gustPhase.mul(0.65)).mul(0.65) : sin(gustPhase.mul(0.73).add(seed.z.mul(11.0))).mul(0.28));
  const swayed = vec3(swayedX, swayedY, swayedZ);

  const vDir = velocity.add(vec3(sin(gustPhase).mul(1.8), float(0), cos(gustPhase).mul(1.8)).mul(fall.style === 0 ? intensity : float(0.35)));
  const streak = vDir.mul(fall.trail * (fall.style === 0 ? 1 : 0.7));
  const streakLen = max(length(streak), 1e-4);
  const maxStretch = fall.style === 0 ? 0.36 : fall.style === 3 ? 0.55 : fall.width;
  const clampedLen = min(max(streakLen, float(fall.width)), float(maxStretch));
  const sizeJitter = float(0.70).add(seed.x.mul(0.65));
  const trail = fall.trail > 0
    ? streak.mul(clampedLen.div(streakLen)).mul(sizeJitter)
    : vec3(0, fall.width, 0).mul(sizeJitter);
  const toEye = normalize(swayed.negate().add(vec3(1e-5, 0, 0)));
  const sideDir = normalize(cross(trail, toEye).add(vec3(1e-5, 0, 0)));
  const upDir = fall.trail > 0 ? trail : normalize(cross(toEye, sideDir)).mul(fall.width).mul(sizeJitter);
  const side = sideDir.mul(fall.width).mul(sizeJitter);
  material.positionNode = swayed.add(upDir.mul(positionGeometry.y.sub(0.5))).add(side.mul(positionGeometry.x));

  const range = length(swayed);
  const nearFade = smoothstep(1.0, 2.8, range);
  const farFade = smoothstep(box * 0.28, box * 0.5, range).oneMinus();
  const fade = varying(nearFade.mul(farFade));
  // Align Mie backscatter with the active celestial light (Sun by day, Moon at night).
  const cosSun = varying(dot(normalize(swayed.add(vec3(0, 1e-5, 0))), sky.sunDirection));
  const beamLit = varying(flashlightIrradiance(sky, cameraPosition.add(swayed)));
  const directPass = sky.airVeil.w.mul(0.82).oneMinus();
  const invPi = float(1 / Math.PI);

  const qUv = uv().mul(2).sub(1); // -1..1 across quad
  let shapeAlpha: Node<"float">;
  let baseCol: Node<"vec3">;
  if (fall.style === 0) {
    // Needle-fine Gaussian rain streak with brighter lower droplet head (+qUv.y along downward vDir) and feathered tail.
    const across = exp(qUv.x.mul(qUv.x).mul(-11.0));
    const along = pow(max(float(0), float(1).sub(abs(qUv.y))), float(1.45)).mul(float(0.62).add(qUv.y.mul(0.38)));
    shapeAlpha = across.mul(along);
    // Backlit Mie specular sparkle toward active light + crisp lightning flash glint (in consistent Radiance units).
    const glint = pow(max(cosSun, float(0)), float(6.0)).mul(0.85).add(0.10);
    const flash = vec3(0.75, 0.88, 1.35).mul(flashBoost.mul(0.95));
    baseCol = sky.skyLight.rgb.mul(0.58)
      .add(sky.skySideLight.rgb.mul(0.35))
      .add(sky.sunLight.rgb.mul(glint.mul(0.75).mul(directPass)))
      .mul(invPi)
      .add(flash);
  } else if (fall.style === 3) {
    // Soft swirling desert sand/dust wisp tinted warm Saharan amber/ochre (energy-conserving albedo <= 0.78).
    const r2 = dot(qUv, qUv);
    shapeAlpha = exp(r2.mul(-3.8)).mul(smoothstep(1.0, 0.2, r2));
    const dustAlb = vec3(0.78, 0.54, 0.34);
    const mie = pow(max(cosSun, float(0)), float(3.0)).mul(0.50).add(0.18);
    baseCol = sky.skyLight.rgb.mul(0.75).add(sky.sunLight.rgb.mul(mie.mul(0.85).mul(directPass))).mul(invPi).mul(dustAlb);
  } else {
    // Soft radial snowflake.
    const r2 = dot(qUv, qUv);
    shapeAlpha = exp(r2.mul(-5.0)).mul(smoothstep(1.0, 0.2, r2));
    baseCol = sky.skyLight.rgb.mul(0.88).add(sky.sunLight.rgb.mul(0.65).mul(directPass)).mul(invPi);
  }

  material.colorNode = baseCol.add(beamLit.mul(fall.style === 3 ? vec3(0.28, 0.19, 0.11) : vec3(0.24)));
  material.opacityNode = fade.mul(shapeAlpha).mul(fall.opacity).mul(float(0.45).add(intensity.mul(0.75)));
  return { material, eyeInBox, fallen, velocity, seconds, intensity, flashBoost };
}
