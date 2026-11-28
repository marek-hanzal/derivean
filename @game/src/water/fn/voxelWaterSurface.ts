import { type Color, DoubleSide, MeshBasicNodeMaterial, type Node } from "three/webgpu";
import {
  Fn, If, PI, cameraPosition, cameraProjectionMatrixInverse, cameraWorldMatrix, clamp, dot, exp, float,
  getViewPosition, length, max, min, mix, normalize, positionWorld, pow, reflect, screenUV, smoothstep,
  texture, vec2, vec3, vec4,
} from "three/tsl";
import { cloudShadow } from "../../clouds/fn/cloudShadow";
import { faceNodes } from "../../cubes/fn/faceNodes";
import { sunlit } from "../../shadow/fn/sunlit";
import type { ShadowNodes } from "../../shadow/type/ShadowNodes";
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
export function voxelWaterSurface(sky: SkyNodes, shadow: ShadowNodes, color: Color, waves?: WaveNodes, aurora?: AuroraNodes) {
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
    const roughFoot = waveRoughnessNode({
      worldXZ: worldPos.xz,
      windSpd: waves ? waves.waveMeta.z : float(2),
    }) as Node<"vec2">;
    const microRough = roughFoot.x;
    const foot = roughFoot.y;

    const floor = cameraWorldMatrix.mul(vec4(getViewPosition(screenUV, bed, cameraProjectionMatrixInverse), 1));
    const depth = max(positionWorld.y.sub(floor.y), 0.004);

    const toEye = normalize(fromEye.negate());
    const facing = clamp(dot(toEye, normal), 0.02, 1.0);
    const effFacing = mix(facing, max(facing, microRough.mul(0.08).add(0.03)), microRough.mul(0.55).mul(smoothstep(0.02, 0.16, facing)));
    const fresnel = min(pow(effFacing.oneMinus(), 5).mul(0.98).add(0.02), 0.95);
    const rawMirror = reflect(toEye.negate(), normal);
    const mirror = normalize(vec3(rawMirror.x, max(rawMirror.y, microRough.mul(0.04).add(0.008)), rawMirror.z));

    // Full terrain/cliff cascaded shadows + overhead cloud shadows (matches sheetSurface so shaded rivers stay shaded!).
    const sunShadow = sunlit(shadow, positionWorld);
    const sun = sky.sunLight.rgb.mul(sunShadow);
    const light = mix(sky.groundLight.rgb, sky.skyLight.rgb, normal.y.mul(0.5).add(0.5))
      .add(sun.mul(max(dot(normal, sky.sunDirection), 0)));

    // Snell-refracted riverbed/sand + soft optical caustics + Beer-Lambert spectral tint (zero unlit neon night floor!).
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
    const absorb = waves ? waves.waterAbsorb : vec3(0.55, 0.18, 0.08);
    const transmittance = exp(absorb.negate().mul(pathLen));
    const directLift = max(dot(normal, sky.sunDirection), 0);
    const body = waves
      ? waves.waterScatter.mul(sky.skyLight.rgb.mul(0.48).add(sun.mul(directLift.mul(0.38).add(0.14))))
      : vec3(color.r, color.g, color.b).mul(0.65).mul(light).div(PI);
    const underwater = seabedLit.mul(transmittance).add(body.mul(transmittance.oneMinus()));

    // Energy-conserving Fresnel-weighted specular glint matching sheetSurface.
    const specExp = mix(float(260), float(22), microRough);
    const specNorm = specExp.add(2).div(262);
    const glintFresnel = mix(float(0.18), float(1.0), fresnel);
    const glint = sun.mul(pow(max(dot(mirror, sky.sunDirection), 0), specExp)).mul(specNorm).mul(glintFresnel).mul(0.90);

    const auroraRefl = vec3(0).toVar();
    if (aurora) {
      const auroraActive = aurora.chemTime.w.mul(aurora.ovalParams.z);
      If(auroraActive.greaterThan(0.002), () => {
        const cloudVis = shadow.clouds ? cloudShadow(shadow.clouds, positionWorld) : float(1);
        const cloudOpen = clamp(sky.airVeil.w.oneMinus(), 0, 1);
        const localGap = smoothstep(0.22, 0.92, cloudVis);
        const auroraSkyOpen = mix(pow(cloudOpen, 1.6), cloudOpen.mul(localGap), 0.5);
        If(auroraActive.mul(auroraSkyOpen).greaterThan(0.002), () => {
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
      });
    }
    const waterLit = mix(underwater, airLight(sky, mirror, range).add(auroraRefl), fresnel).add(glint);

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
    const foamCos = dot(normal, sky.sunDirection);
    const foamWrap = max(foamCos, 0).mul(0.88).add(smoothstep(-0.25, 0.25, foamCos).mul(0.12));
    const foamLit = mix(vec3(0.54, 0.64, 0.68), vec3(0.86, 0.90, 0.92), foam.y)
      .mul(sky.skyLight.rgb.mul(0.85).add(sun.mul(foamWrap)).add(flashIrr))
      .div(PI);
    const waterFlash = (waves ? waves.waterScatter.mul(0.95) : vec3(color.r, color.g, color.b).mul(0.18))
      .add(vec3(0.06, 0.08, 0.09))
      .mul(flashIrr.mul(0.35));
    const lit = mix(waterLit.add(waterFlash), foamLit, foamFactor);

    const shoreFeather = smoothstep(0.0, 0.06, depth);
    const alpha = clamp(max(shoreFeather.mul(0.94), steepFace.mul(0.92)).add(foamFactor.mul(0.5)), 0.0, 1.0);
    return vec4(airFade(sky, lit, fromEye), alpha);
  })();
  return material;
}
