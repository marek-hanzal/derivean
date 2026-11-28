import { type Color, DoubleSide, MeshBasicNodeMaterial, type Node } from "three/webgpu";
import {
  Fn, If, PI, cameraPosition, cameraProjectionMatrixInverse, cameraWorldMatrix, clamp, dot, exp, float,
  getViewPosition, length, max, min, mix, normalize, positionWorld, pow, reflect, screenUV, smoothstep,
  texture, vec2, vec3, vec4,
} from "three/tsl";
import { cloudShadow } from "../../clouds/fn/cloudShadow";
import type { CloudShade } from "../../clouds/type/CloudShade";
import { faceNodes } from "../../cubes/fn/faceNodes";
import { airFade, airLight } from "../../sky/fn/aerial";
import { auroraReflectNode } from "../../sky/fn/auroraReflect";
import { flashlightIrradiance } from "../../sky/fn/flashlight";
import { skyTransmittance } from "../../sky/fn/radiance";
import type { AuroraNodes } from "../../sky/type/AuroraNodes";
import type { SkyNodes } from "../../sky/type/SkyNodes";
import type { WaveNodes } from "../type/WaveNodes";
import { bedColor } from "./bedColor";
import { bedDepth } from "./bedDepth";
import { waterCausticsNode, waterFoamNode } from "./waterFoam";
import { waveNormalNode, waveRoughnessNode } from "./waveSurface";

// Voxel water: finite 1/8 m dynamic water (rivers, streams, cascades/waterfalls, coastal swash, tidal pools,
// and player-dug basins). Uses Snell refraction (`bedColor`), physical Beer-Lambert clarity (`bedDepth`),
// underwater solar caustics, Fresnel Sky/Sun/Moon/Aurora reflections, and aerated cascade whitewater foam.
export function voxelWaterSurface(sky: SkyNodes, clouds: CloudShade, color: Color, waves?: WaveNodes, aurora?: AuroraNodes) {
  const material = new MeshBasicNodeMaterial({ transparent: true, depthWrite: false, side: DoubleSide, fog: false });
  const face = faceNodes();
  const bed = bedDepth(material);
  const waveTex = waves ? texture(waves.waveTable) : undefined;
  material.positionNode = face.corner;

  material.colorNode = Fn(() => {
    const baseNormal = face.normal.normalize();
    const fromEye = positionWorld.sub(cameraPosition);
    const range = length(fromEye);
    const worldPos = waves ? positionWorld.add(waves.waveOrigin.xyz) : positionWorld;
    const waveTime = waves ? waves.waveMeta.x : sky.skyTime;

    const surf = waves && waveTex
      ? (waveNormalNode({
          worldXZ: worldPos.xz,
          baseY: worldPos.y,
          range,
          waveTex,
          waveMeta: waves.waveMeta,
          waveStats: waves.waveStats,
          shoreInfo: vec4(80, 0, 0, 0),
        }) as Node<"vec4">)
      : undefined;
    const normal = surf ? normalize(mix(baseNormal, surf.xyz, max(baseNormal.y, 0).mul(0.55))) : baseNormal;
    const foot = (waveRoughnessNode({
      worldXZ: worldPos.xz,
      windSpd: waves ? waves.waveMeta.z : float(2),
    }) as Node<"vec2">).y;

    const floor = cameraWorldMatrix.mul(vec4(getViewPosition(screenUV, bed, cameraProjectionMatrixInverse), 1));
    const depth = max(positionWorld.y.sub(floor.y), 0.01);

    const toEye = normalize(fromEye.negate());
    const facing = clamp(dot(toEye, normal), 0.02, 1.0);
    const fresnel = min(pow(facing.oneMinus(), 5).mul(0.96).add(0.02), 0.88);
    const rawMirror = reflect(toEye.negate(), normal);
    const mirror = normalize(vec3(rawMirror.x, max(rawMirror.y, 0.02), rawMirror.z));

    const sunShadow = cloudShadow(clouds, positionWorld);
    const sun = sky.sunLight.mul(sunShadow);
    const light = mix(sky.groundLight, sky.skyLight, normal.y.mul(0.5).add(0.5))
      .add(sun.mul(max(dot(normal, sky.sunDirection), 0)));

    // Snell-refracted riverbed/sand + soft optical caustics + Beer-Lambert spectral tint.
    const refrAmp = clamp(depth.mul(0.018), 0, 0.022).div(max(range.mul(0.12), 0.6)).mul(smoothstep(0.02, 0.35, depth));
    const refrUv = clamp(screenUV.add(vec2(normal.x, normal.z).mul(refrAmp)), vec2(0.002), vec2(0.998));
    const floorWorld = waves ? floor.xyz.add(waves.waveOrigin.xyz) : floor.xyz;
    const caustic = waterCausticsNode({
      floorWorld,
      sunDir: sky.sunDirection,
      depth,
      time: waveTime,
      range,
      foot,
    }) as Node<"float">;
    const seabed = bedColor(material, refrUv).rgb;
    const seabedLit = seabed.add(seabed.mul(sun).mul(caustic).mul(0.34));

    const pathLen = depth.div(max(facing, 0.25));
    const transmittance = exp(vec3(-0.55, -0.18, -0.08).mul(pathLen));
    const body = vec3(color.r, color.g, color.b).mul(0.65).mul(light).div(PI).add(vec3(0.002, 0.012, 0.022));
    const underwater = seabedLit.mul(transmittance).add(body.mul(transmittance.oneMinus()));

    const glint = sun.mul(pow(max(dot(mirror, sky.sunDirection), 0), 220)).mul(0.75);
    const cloudOpen = clamp(sky.airVeil.w.oneMinus(), 0, 1);
    const localGap = smoothstep(0.22, 0.92, sunShadow);
    const auroraSkyOpen = mix(pow(cloudOpen, 1.6), cloudOpen.mul(localGap), 0.5);
    const auroraRefl = vec3(0).toVar();
    if (aurora) {
      If(aurora.chemTime.w.mul(auroraSkyOpen).greaterThan(0.002), () => {
        auroraRefl.assign(
          (auroraReflectNode({
            dirEnu: mirror,
            ecefEast: aurora.ecefEast,
            ecefUp: aurora.ecefUp,
            ecefSouth: aurora.ecefSouth,
            eyeEcefNorm: aurora.eyeEcefNorm,
            dipoleNorth: aurora.dipoleNorth,
            sunEcef: aurora.sunEcef,
            ovalParams: aurora.ovalParams,
            chemTime: aurora.chemTime,
          }) as Node<"vec3">).mul(skyTransmittance(sky, mirror)).mul(auroraSkyOpen).mul(1.15),
        );
      });
    }
    const waterLit = mix(underwater, airLight(sky, mirror, range).add(auroraRefl), fresnel).add(glint).add(auroraRefl.mul(0.10));

    // Universal cellular aerated foam: frothy vertical waterfalls/cascades + lacy riverbank/rock contact!
    const steepFace = clamp(float(0.88).sub(max(baseNormal.y, 0)).mul(2.5), 0, 1);
    const turb = surf ? max(surf.w.mul(0.8), steepFace) : steepFace;
    const foam = waterFoamNode({
      worldPos,
      normal: baseNormal,
      flowDir: vec2(baseNormal.x, baseNormal.z).mul(2.2),
      depth,
      turbulence: turb,
      time: waveTime,
      range,
      foot,
    }) as Node<"vec2">;
    const foamFactor = foam.x;
    const flashIrr = flashlightIrradiance(sky, worldPos, normal);
    const foamLit = mix(vec3(0.80, 0.90, 0.94), vec3(0.96, 0.99, 1.0), foam.y)
      .mul(sky.skyLight.mul(0.55).add(sun.mul(max(dot(normal, sky.sunDirection), 0).mul(0.45).add(0.1))).add(flashIrr.mul(0.32)));
    const lit = mix(waterLit.add(flashIrr.mul(0.12)), foamLit, foamFactor);

    const alpha = clamp(smoothstep(0.0, 0.02, depth).mul(0.92).add(foamFactor.mul(0.5)).add(steepFace.mul(0.3)), 0.15, 1.0);
    return vec4(airFade(sky, lit, fromEye), alpha);
  })();
  return material;
}
