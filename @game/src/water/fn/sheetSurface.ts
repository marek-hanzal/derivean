// Cohesive WebGPU ocean & lake surface material (~270 lines): binds 3D short-crested wave displacement,
// Snell coastal wave refraction, branched above-water (refraction/Beer-Lambert/foam) vs underwater
// (Snell's Window/TIR) fragment shading, and daytime-gated aurora reflections in one material graph.
import { DoubleSide, MeshBasicNodeMaterial, type Node } from "three/webgpu";
import {
  Discard, Fn, If, PI, cameraPosition, cameraProjectionMatrix, cameraProjectionMatrixInverse, cameraViewMatrix, cameraWorldMatrix,
  clamp, dot, exp, float, frontFacing, getViewPosition, length, max, min, mix, modelWorldMatrix, normalize, pow, reflect,
  screenUV, select, smoothstep, sqrt, texture, varying, vec2, vec3, vec4,
} from "three/tsl";
import { cloudShadow } from "../../clouds/fn/cloudShadow";
import { faceNodes } from "../../cubes/fn/faceNodes";
import { levelClip, levelRows } from "../../cubes/fn/levelClip";
import type { LevelHeights } from "../../cubes/service/LevelHeights";
import type { LevelTable } from "../../cubes/type/LevelTable";
import { sunlit } from "../../shadow/fn/sunlit";
import type { ShadowNodes } from "../../shadow/type/ShadowNodes";
import { airFade, airLight } from "../../sky/fn/aerial";
import { auroraReflectNode } from "../../sky/fn/auroraReflect";
import { flashlightIrradiance } from "../../sky/fn/flashlight";
import { skyTransmittance } from "../../sky/fn/radiance";
import type { AuroraNodes } from "../../sky/type/AuroraNodes";
import type { SkyNodes } from "../../sky/type/SkyNodes";
import { horizonDrop } from "../../sphere/fn/curveHorizon";
import type { WaveNodes } from "../type/WaveNodes";
import { bedColor } from "./bedColor";
import { bedDepth } from "./bedDepth";
import { sampleShoreField } from "./shoreField";
import { waterCausticsNode, waterFoamNode } from "./waterFoam";
import { waveDisplaceNode, waveNormalNode, waveRoughnessNode } from "./waveSurface";

// Seas and lakes: short-crested 3D ocean waves + Snell coastal wave refraction + optical Snell seabed
// refraction + Beer-Lambert spectral absorption + underwater caustics + backlit SSS + Aurora reflections + foam.
export function sheetSurface(
  sky: SkyNodes,
  levels: LevelTable,
  shadow: ShadowNodes,
  waves: WaveNodes,
  aurora?: AuroraNodes,
  land?: LevelHeights["nodes"],
) {
  // `transparent: true` keeps sheets in Three's transparent pass AFTER opaque terrain + `bedDepth`/`bedColor`
  // snapshots (`NodeUpdateType.RENDER`), while `depthWrite: true` stops farther waves from ever overdrawing
  // nearer crests/undersides and feeds exact 3D wave depth into underwater optics, clouds, and solar glare.
  const material = new MeshBasicNodeMaterial({ transparent: true, depthWrite: true, side: DoubleSide, fog: false });
  const face = faceNodes();
  const bed = bedDepth(material);
  const waveTex = texture(waves.waveTable);

  const renderBase = modelWorldMatrix.mul(vec4(face.corner, 1)).xyz;
  const worldBaseXZ = renderBase.xz.add(waves.waveOrigin.xz);
  const worldBaseY = renderBase.y.add(waves.waveOrigin.y);
  const vertRange = length(renderBase.sub(cameraPosition));
  const seaWorldY = waves.waveMeta.w.add(waves.waveMeta.y);
  const vertShore = sampleShoreField(land, levels, renderBase.xz, seaWorldY);
  const vertDisp = waveDisplaceNode({
    worldXZ: worldBaseXZ,
    baseY: worldBaseY,
    range: vertRange,
    waveTex,
    waveMeta: waves.waveMeta,
    waveStats: waves.waveStats,
    shoreInfo: vertShore,
  }) as Node<"vec4">;
  const displaced = renderBase.add(vertDisp.xyz);
  const dropNode = horizonDrop(displaced, sky.sphereRadius);

  material.positionNode = face.corner;
  material.vertexNode = cameraProjectionMatrix.mul(
    cameraViewMatrix.mul(vec4(displaced.x, displaced.y.sub(dropNode), displaced.z, 1)),
  );

  const waveRender = varying(displaced, "vWaveRender");
  const drop = varying(dropNode, "vSheetDrop");
  const baseY = varying(worldBaseY, "vWaveBaseY");
  const shoreVary = varying(vertShore, "vWaveShore");

  material.colorNode = Fn(() => {
    // Sheets of two levels would blend twice where they overlapped, so a sheet ends at its square.
    levelClip(levelRows(levels, face).row, waveRender, 4, 0);
    const fromEye = waveRender.sub(cameraPosition);
    const range = length(fromEye);
    const worldPos = waveRender.add(waves.waveOrigin.xyz);

    const surf = waveNormalNode({
      worldXZ: worldPos.xz,
      baseY,
      range,
      waveTex,
      waveMeta: waves.waveMeta,
      waveStats: waves.waveStats,
      shoreInfo: shoreVary,
    }) as Node<"vec4">;
    const normal = surf.xyz.normalize();
    const whitecap = surf.w;
    // Evaluate footprint & Cox-Munk microfacet roughness ONCE in uniform control flow (feeds both foam/caustic AA
    // and grazing BRDF without calling dpdx/dpdy inside dynamic above/underwater branches!).
    const roughFoot = waveRoughnessNode({
      worldXZ: worldPos.xz,
      windSpd: waves.waveMeta.z,
    }) as Node<"vec2">;
    const microRough = roughFoot.x;
    const foot = roughFoot.y;

    const floor = cameraWorldMatrix.mul(vec4(getViewPosition(screenUV, bed, cameraProjectionMatrixInverse), 1));
    const rawDepth = max(waveRender.y.sub(drop).sub(floor.y), 0);
    // In deep ocean where seabed lies beyond camera.far (`bed <= 1e-6`), treat water as abyssal (80 m)
    // so grazing ocean waves never refract the bright lower sky dome through thin fake depth.
    const depth = select(bed.x.lessThanEqual(1e-6), float(80), rawDepth);
    // Geometric face orientation (`frontFacing`) determines above vs underwater view. Never discard a
    // back-facing water underside that lies above eye level (prevents ever "seeing under the skirt" when
    // crossing waves); only discard hidden crest back-faces strictly below eye level or top-faces when deep under.
    const eyeDepth = waves.waveOrigin.w;
    const fromBelow = frontFacing.not();
    const hiddenCrestBack = fromBelow.and(waveRender.y.lessThan(cameraPosition.y.sub(0.04)));
    const hiddenUnderTop = fromBelow.not().and(eyeDepth.greaterThan(0.25));
    If(hiddenCrestBack.or(hiddenUnderTop).or(fromBelow.not().and(depth.lessThan(0.002))), () => {
      Discard();
    });

    const toEye = normalize(fromEye.negate());
    // Terrain/cliff shadow cascades + overhead cloud shadows gate surface glint, caustics & Snell's Window Sun disc.
    const sunShadow = sunlit(shadow, waveRender);
    const sun = sky.sunLight.rgb.mul(sunShadow);
    // Tropospheric clouds sit far below the 92-340 km thermospheric aurora: only sample standalone cloudShadow
    // when aurora is actually active (saves 4-8 cloud shadow fetches/pixel across 100% of daytime ocean!).
    const auroraSkyOpen = float(0).toVar();
    if (aurora) {
      If(aurora.chemTime.w.mul(aurora.ovalParams.z).greaterThan(0.002), () => {
        const cloudVis = shadow.clouds ? cloudShadow(shadow.clouds, waveRender) : float(1);
        const cloudOpen = clamp(sky.airVeil.w.oneMinus(), 0, 1);
        const localGap = smoothstep(0.22, 0.92, cloudVis);
        auroraSkyOpen.assign(mix(pow(cloudOpen, 1.6), cloudOpen.mul(localGap), 0.5));
      });
    }

    // Pre-sample refracted seabed colour in uniform control flow for WGSL textureSample uniformity,
    // then dynamically branch above-water vs underwater shading so each side pays ONLY its own ALU!
    const shoreLock = smoothstep(0.04, 0.75, depth);
    const refrAmp = clamp(depth.mul(0.016), 0, 0.026).div(max(range.mul(0.10), 0.75)).mul(shoreLock);
    const refrUv = clamp(screenUV.add(vec2(normal.x, normal.z).mul(refrAmp)), vec2(0.002), vec2(0.998));
    const seabedRaw = bedColor(material, refrUv).rgb;

    const resultCol = vec3(0).toVar();
    const resultAlpha = float(1).toVar();

    If(fromBelow, () => {
      // Underwater upward view: living liquid-glass Snell's Window & undulating TIR ceiling (skips all above-water foam/caustics!).
      const nDown = normal.negate();
      const cosUnder = clamp(dot(toEye, nDown), 0, 1);
      const sin2Air = float(1.777).mul(float(1).sub(cosUnder.mul(cosUnder)));
      const cosAir = sqrt(max(float(0.001), float(1).sub(sin2Air)));
      const airDir = normalize(toEye.negate().mul(1.333).add(nDown.mul(cosUnder.mul(1.333).sub(cosAir))));

      const auroraRefl = vec3(0).toVar();
      if (aurora) {
        If(aurora.chemTime.w.mul(aurora.ovalParams.z).mul(auroraSkyOpen).greaterThan(0.002), () => {
          const auRay = vec3(airDir.x, max(airDir.y, 0.02), airDir.z);
          auroraRefl.assign(
            (auroraReflectNode({
              dirEnu: auRay,
              ecefEast: aurora.ecefEast,
              ecefUp: aurora.ecefUp,
              ecefSouth: aurora.ecefSouth,
              eyeEcefNorm: aurora.eyeEcefNorm,
              dipoleNorth: aurora.dipoleNorth,
              sunEcef: aurora.sunEcef,
              ovalParams: aurora.ovalParams,
              chemTime: aurora.chemTime,
            }) as Node<"vec3">).mul(skyTransmittance(sky, auRay)).mul(auroraSkyOpen).mul(1.25),
          );
        });
      }

      const sunDot = max(dot(airDir, sky.sunDirection), 0);
      const windowSun = sun.mul(pow(sunDot, 36).mul(0.56).add(pow(sunDot, 5).mul(0.11)));
      const skyThrough = airLight(sky, vec3(airDir.x, max(airDir.y, 0.05), airDir.z), float(60));
      const rippleShimmer = clamp(float(0.72).add(nDown.y.negate().oneMinus().mul(2.4)), 0.55, 1.25);
      const windowSky = skyThrough.mul(vec3(0.64, 0.90, 0.98)).mul(0.72)
        .add(windowSun.mul(vec3(0.78, 0.96, 1.0)))
        .mul(rippleShimmer)
        .add(auroraRefl);
      const insideCone = smoothstep(0.56, 0.72, cosUnder);
      const fresnelAir = clamp(pow(float(1).sub(cosAir), 4.5).mul(0.98).add(0.02), 0.02, 1.0);
      const windowTransmit = insideCone.mul(fresnelAir.oneMinus());
      const tirRefl = reflect(toEye.negate(), nDown);
      const tirFacet = pow(max(dot(tirRefl, vec3(sky.sunDirection.x, sky.sunDirection.y.negate(), sky.sunDirection.z)), 0), 14).mul(0.38);
      const tirRipple = clamp(nDown.y.negate().oneMinus().mul(4.2), 0, 1);
      // Match underwater TIR ceiling scale directly to underwater.ts waterFog (waterScatter * 5.6) without unlit cyan floor.
      const tirLiquid = mix(waves.waterScatter.mul(4.6), waves.waterScatter.mul(7.4), tirRipple.mul(0.55).add(tirFacet));
      const tirDepthCol = tirLiquid.mul(sky.skyLight.rgb.mul(0.50).add(sun.mul(max(sky.sunDirection.y, 0).mul(0.44)))).add(auroraRefl.mul(0.18));
      const grazingCalm = smoothstep(42.0, 12.0, range);
      const underRaw = mix(tirDepthCol, windowSky, windowTransmit);
      resultCol.assign(mix(tirDepthCol, underRaw, grazingCalm));
    }).Else(() => {
      // Above-water view: skips all Snell's Window & TIR calculations!
      const facing = clamp(dot(toEye, normal), 0.02, 1.0);
      const effFacing = mix(facing, max(facing, microRough.mul(0.08).add(0.03)), microRough.mul(0.55).mul(smoothstep(0.02, 0.16, facing)));
      const fresnel = min(pow(effFacing.oneMinus(), 5).mul(0.98).add(0.02), 0.95);
      const rawMirror = reflect(toEye.negate(), normal);
      const mirror = normalize(vec3(rawMirror.x, max(rawMirror.y, microRough.mul(0.04).add(0.008)), rawMirror.z));

      const floorWorld = floor.xyz.add(waves.waveOrigin.xyz);
      const caustic = waterCausticsNode({
        floorWorld,
        sunDir: sky.sunDirection,
        depth,
        time: waves.waveMeta.x,
        range,
        foot,
      }) as Node<"float">;
      const seabedLit = seabedRaw.add(seabedRaw.mul(sun).mul(caustic).mul(0.38));

      const pathLen = depth.div(max(facing, 0.30));
      const transmittance = exp(waves.waterAbsorb.negate().mul(pathLen));
      const directLift = max(dot(normal, sky.sunDirection), 0);
      const depthShade = mix(float(1.0), float(0.45), exp(depth.div(-18)).oneMinus());
      const deepScatter = waves.waterScatter
        .mul(depthShade)
        .mul(sky.skyLight.rgb.mul(0.48).add(sun.mul(directLift.mul(0.38).add(0.14))));

      const crestLift = smoothstep(0.15, 1.45, worldPos.y.sub(waves.waveMeta.w.add(waves.waveMeta.y)));
      // Active-source SSS (Sun by day, Moon by night) with smooth low-elevation curve & water-chemistry tint.
      const backLit = pow(max(dot(toEye, sky.sunDirection.negate()), 0), 4.0).mul(smoothstep(0.0, 0.14, sky.sunDirection.y));
      const steepCrest = clamp(normal.y.oneMinus().mul(2.8).add(crestLift.mul(0.65)), 0, 1);
      const sssTint = mix(vec3(0.012, 0.24, 0.22), waves.waterScatter.mul(14.0), 0.55);
      const sss = sssTint.mul(sun).mul(backLit).mul(steepCrest).mul(0.32);
      const underwater = seabedLit.mul(transmittance).add(deepScatter.mul(transmittance.oneMinus())).add(sss);

      const auroraRefl = vec3(0).toVar();
      if (aurora) {
        If(aurora.chemTime.w.mul(aurora.ovalParams.z).mul(auroraSkyOpen).greaterThan(0.002), () => {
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
            }) as Node<"vec3">).mul(skyTransmittance(sky, mirror)).mul(auroraSkyOpen).mul(1.25),
          );
        });
      }

      // Energy-conserving Fresnel-weighted specular glint (roughness-normalized, single aurora reflection).
      const specExp = mix(float(260), float(22), microRough);
      const specNorm = specExp.add(2).div(262);
      const glintFresnel = mix(float(0.18), float(1.0), fresnel);
      const glint = sun.mul(pow(max(dot(mirror, sky.sunDirection), 0), specExp)).mul(specNorm).mul(glintFresnel).mul(0.95);
      const reflectedSky = airLight(sky, mirror, range).add(auroraRefl);
      const waterLit = mix(underwater, reflectedSky, fresnel).add(glint);

      const windSpd = waves.waveMeta.z;
      const shoreGradLen = length(shoreVary.yz);
      const shoreDir = shoreVary.yz.div(max(shoreGradLen, float(1e-4)));
      const shoreFlowBlend = shoreVary.w.mul(smoothstep(10.0, 1.0, shoreVary.x)).mul(smoothstep(0.015, 0.06, shoreGradLen));
      const openFlow = vec2(normal.x.negate(), normal.z.negate()).mul(windSpd.mul(0.25).add(0.8));
      const flowDir = mix(openFlow, shoreDir.mul(2.2), shoreFlowBlend);
      const smoothGroundWorld = seaWorldY.sub(shoreVary.x);
      const smoothFoamDepth = select(
        shoreVary.w.greaterThan(0.5),
        max(worldPos.y.sub(smoothGroundWorld), float(0)),
        depth,
      );
      const foam = waterFoamNode({
        worldPos,
        normal,
        flowDir,
        depth: smoothFoamDepth,
        turbulence: whitecap.mul(0.88),
        time: waves.waveMeta.x,
        range,
        foot,
      }) as Node<"vec2">;
      const foamFactor = foam.x;
      const flashIrr = flashlightIrradiance(sky, worldPos, normal);
      // Physically-scaled Radiance foam (E / pi): never outshines 88% snow and never leaks sun onto back-facing waves.
      const foamCos = dot(normal, sky.sunDirection);
      const foamWrap = max(foamCos, 0).mul(0.88).add(smoothstep(-0.25, 0.25, foamCos).mul(0.12));
      const foamLit = mix(vec3(0.46, 0.58, 0.64), vec3(0.84, 0.88, 0.91), foam.y)
        .mul(sky.skyLight.rgb.mul(0.85).add(sun.mul(foamWrap)).add(flashIrr))
        .div(PI);
      const waterFlash = waves.waterScatter.mul(0.95).add(vec3(0.06, 0.08, 0.09)).mul(flashIrr.mul(0.35));
      const aboveColor = mix(waterLit.add(waterFlash), foamLit, foamFactor);

      const relief = mix(vec3(0.2, 0.36, 0.52), vec3(0.07, 0.15, 0.3), exp(depth.div(-12)).oneMinus());
      const shoreFeather = smoothstep(0.0, 0.14, depth);
      resultCol.assign(airFade(sky, mix(aboveColor, relief, sky.plain), fromEye));
      resultAlpha.assign(mix(shoreFeather, exp(depth.div(-0.85)).oneMinus().mul(shoreFeather), sky.plain));
    });

    return vec4(resultCol, resultAlpha);
  })();
  return material;
}
