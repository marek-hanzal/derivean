// Cohesive WebGPU post-processing & cloud output chain (~721 lines): owns the single-sampled HDR scene target,
// half-res GTAO+SSGI + bilateral denoise passes, 0.25x volumetric fog & crepuscular god-rays, full-grid temporal
// cloud march/resolve, physical Descartes+Airy multi-rainbow optics, Karis-weighted FXAA, and underwater compose.
import {
  DepthTexture, FloatType, HalfFloatType, LinearFilter, Matrix4, NearestFilter, type Node, NodeMaterial, type PerspectiveCamera, QuadMesh, RedFormat, RenderTarget,
  type Scene, Vector2, Vector3, Vector4, type WebGPURenderer,
} from "three/webgpu";
import {
  Fn, If, abs, clamp, float, floor, fract, hash, ivec2, log2, max, min, mix, perspectiveDepthToViewZ, sampler, samplerComparison, screenCoordinate, select, texture, textureLoad,
  uint, uniform, uv, vec2, vec3, vec4,
} from "three/tsl";
import type { LevelHeights } from "../../cubes/service/LevelHeights";
import type { LevelTable } from "../../cubes/type/LevelTable";
import type { ShadowNodes } from "../../shadow/type/ShadowNodes";
import type { FogState } from "../../sky/fn/fogModel";
import { fxaaHdrNode } from "../../sky/fn/fxaaHdr";
import { gtaoApplyNode, gtaoBlurNode, gtaoCloudApplyNode, gtaoSsgiNode, linearHalfDepthNode } from "../../sky/fn/gtaoSsgi";
import { sampleSkyLut } from "../../sky/fn/radiance";
import { rainbowNode } from "../../sky/fn/rainbow";
import { solarGlareNode } from "../../sky/fn/solarGlare";
import { createFogPass } from "../../sky/service/FogPass";
import type { SkyNodes } from "../../sky/type/SkyNodes";
import { sampleShoreField } from "../../water/fn/shoreField";
import { underwaterNode } from "../../water/fn/underwater";
import type { WaveNodes } from "../../water/type/WaveNodes";
import { tornadoMarchNode } from "../../weather/fn/tornadoMarch";
import type { TornadoNodes } from "../../weather/service/TornadoVault";
import { HazeDepth, MarchScale, Persistence } from "../constant/march";
import { cloudArgs } from "../fn/cloudArgs";
import { marchNode } from "../fn/marchNode";
import { resolveNode } from "../fn/resolveNode";
import type { CloudNodes } from "../type/CloudNodes";

const AoScale = 0.5;

function picture() {
  const made = new RenderTarget(1, 1, { type: HalfFloatType, depthBuffer: false });
  made.texture.minFilter = made.texture.magFilter = LinearFilter;
  return made;
}

// The renderer's output chain:
// 1. Draws the 3D scene into a single-sampled HDR half-float target (`scene`) with reversed Float32 `depth`.
// 2. Computes half-resolution Ground-Truth Ambient Occlusion (GTAO) + 1-bounce Screen-Space Global Illumination
//    (SSGI / HBIL) directly from `depth` + `scene`, denoised with an edge-stopping cross-bilateral filter.
// 3. Marches and temporally resolves volumetric clouds, then composites GTAO + SSGI + clouds onto the screen
//    where AgX tone mapping runs once.
export function createCloudPass(
  clouds: CloudNodes,
  sky: SkyNodes,
  waves: WaveNodes,
  shadow: ShadowNodes,
  levels: LevelTable,
  land: LevelHeights["nodes"] | undefined,
  viewDistance: number,
  tornado?: TornadoNodes,
) {
  const depth = new DepthTexture(1, 1, FloatType);
  // Single-sampled HDR target + perceptual-luma FXAA avoids 4x MSAA tile spills (48 -> 12 B/px on TBDR GPUs)
  // and 4x MSAA depth/color water copies while keeping Retina 1.5x edges silky smooth.
  const scene = new RenderTarget(1, 1, { type: HalfFloatType, samples: 0, depthTexture: depth });
  scene.texture.minFilter = scene.texture.magFilter = LinearFilter;
  const marched = picture();
  const memory = [picture(), picture()];
  const aoRaw = picture();
  const aoBlur = picture();
  // Shared half-res linear depth pyramid (r32float, NearestFilter — always read via textureLoad): eliminates ~35M
  // scattered full-res D32F loads & perspective divisions across GTAO, GTAO blur, cloud march/resolve, and FogPass!
  const depthHalf = new RenderTarget(1, 1, { format: RedFormat, type: FloatType, depthBuffer: false });
  depthHalf.texture.minFilter = depthHalf.texture.magFilter = NearestFilter;
  depthHalf.texture.generateMipmaps = false;

  const near = uniform(0.05);
  const far = uniform(1000);
  const turn = uniform(new Matrix4());
  const lens = uniform(new Vector2(1, 1));
  const jitter = uniform(0);
  const pastClip = uniform(new Matrix4());
  const pastMoved = uniform(new Vector4());
  const texel = uniform(new Vector2(1, 1));
  const persistence = uniform(0);
  const marchSize = uniform(new Vector2(1, 1));
  const fullSize = uniform(new Vector2(1, 1));
  const invFullSize = uniform(new Vector2(1, 1));
  const aoSize = uniform(new Vector2(1, 1));
  const aoTexel = uniform(new Vector2(1, 1));
  const sunScreen = uniform(new Vector4(0.5, 0.5, -1, 0));
  const ocularState = uniform(new Vector4(0, 0, 0, 0));
  const bleachSpots = Array.from({ length: 6 }, () => uniform(new Vector4(0.5, 0.5, 0, 0)));
  const viewAspect = uniform(1);
  const overSpread = uniform(1 / Math.log2(1000));
  const camRight = uniform(new Vector3(1, 0, 0));
  const camUp = uniform(new Vector3(0, 1, 0));
  const camForward = uniform(new Vector3(0, 0, -1));
  const eyeWorld = uniform(new Vector3());
  const waterMeta = uniform(new Vector4(0, 0, 0, 0));
  const blurMeta = uniform(new Vector4(0, 0, 1, 1));
  const uwSunDir = uniform(new Vector3(0, 1, 0));
  const uwSunColor = uniform(new Vector3(0, 0, 0));
  const auroraUnder = uniform(new Vector4(0, 0, 0, 0));
  const cloudFlashPos = uniform(new Vector4(0, 0, 0, 0));
  const rainbowParams = uniform(new Vector4(0, 0, 1, 0));
  const fallbackVortex = uniform(new Vector4(0, 0, 0, 0));
  const fallbackBase = uniform(new Vector3());
  const fallbackMeta = uniform(new Vector4(460, 1750, 0.08, 0));
  const fallbackSpin = uniform(new Vector4(0, 1, 0, 0));
  const fallbackLife = uniform(new Vector4(1, 0, 1, 0));
  const torBase = tornado ? tornado.basePos : fallbackBase;
  const torMeta = tornado ? tornado.funnelMeta : fallbackMeta;
  const torSpin = tornado ? tornado.spinMeta : fallbackSpin;
  const torLife = tornado ? tornado.lifeMeta : fallbackLife;
  const torVortex = tornado ? tornado.cloudVortex : fallbackVortex;

  const sceneNode = texture(scene.texture);
  const depthNode = texture(depth);
  const waveTex = texture(waves.waveTable);
  const marchedNode = texture(marched.texture);
  const rememberedNode = texture(memory[0].texture);
  const shownNode = texture(memory[1].texture);
  const aoRawNode = texture(aoRaw.texture);
  const aoBlurNode = texture(aoBlur.texture);
  const halfDepthNode = texture(depthHalf.texture);

  const fogPass = createFogPass({
    sky,
    clouds,
    shadow,
    halfDepthNode,
    far,
    lens,
    turn,
    halfSize: aoSize,
    auroraUnder,
  });

  const viewRay = (at: Node<"vec2">) => vec3(at.x.mul(2).sub(1).mul(lens.x), at.y.mul(-2).add(1).mul(lens.y), -1);
  const direction = (at: Node<"vec2">) => turn.mul(vec4(viewRay(at).normalize(), 0)).xyz;
  const ahead = (at: Node<"vec2">) => {
    const stored = texture(depth, at).x;
    return select(stored.lessThanEqual(0), far, perspectiveDepthToViewZ(stored, near, far).negate());
  };

  // Single half-res linear depth extraction pass (1 D32F load/half-res pixel) shared by all half/quarter-res passes.
  const depthDownPass = new NodeMaterial();
  depthDownPass.fragmentNode = linearHalfDepthNode({
    px: screenCoordinate.xy,
    depthTex: depthNode,
    fullSize,
    near,
    far,
  });

  // Half-res GTAO + 1-bounce SSGI pass (reads shared L2-hot half-res linear depth).
  const gtaoPass = new NodeMaterial();
  gtaoPass.fragmentNode = gtaoSsgiNode({
    halfDepthTex: halfDepthNode,
    sceneTex: sceneNode,
    linear: sampler(sceneNode),
    far,
    lens,
    fullSize,
    halfSize: aoSize,
    px: screenCoordinate.xy,
    refLum: sky.refLuminance,
  });

  // Edge-stopping 3x3 cross-bilateral filter for half-res GTAO + SSGI.
  const gtaoFilter = new NodeMaterial();
  gtaoFilter.fragmentNode = gtaoBlurNode({
    at: uv(),
    rawTex: aoRawNode,
    halfDepthTex: halfDepthNode,
    linear: sampler(aoRawNode),
    far,
    halfSize: aoSize,
    texel: aoTexel,
  });

  const march = new NodeMaterial();
  march.fragmentNode = Fn(() => {
    // Align cloud ray UV to the EXACT full-res pixel center `min(halfPx * 2, maxFull)` sampled by linearHalfDepthNode (DREV-042).
    const maxFull = max(fullSize.sub(1), vec2(0));
    const halfPx = ivec2(clamp(floor(screenCoordinate.xy), vec2(0), max(aoSize.sub(1), vec2(0))));
    const rayAt = min(vec2(halfPx).mul(2), maxFull).add(0.5).div(fullSize);
    const ray = viewRay(rayAt);
    const dir = direction(rayAt);
    const aheadHalf = textureLoad(depthHalf.texture, halfPx).x;
    const limit = min(float(Math.max(viewDistance * 2.2, 95000)), aheadHalf.mul(ray.length()));
    // Each pixel starts the frames' golden-ratio sequence at a white-noise hash of its own: while turning, any
    // un-averaged frame shows isotropic grain instead of a slanted IGN hatch that strobes across thin clouds.
    const dither = fract(hash(uint(screenCoordinate.x).add(uint(screenCoordinate.y).mul(uint(65521)))).add(jitter));
    // Unified photometric radiance inputs (E / pi) for clouds & rain curtains + shared Daylight moonlight +
    // overcast-matched horizon sky so distant clouds, rain curtains, and terrain dissolve into the exact same air!
    const invPi = float(1 / Math.PI);
    const skyDirCol = mix(sampleSkyLut(sky, dir), sky.airVeil.xyz, sky.airVeil.w.mul(0.85));
    return marchNode({
      direction: dir,
      limit,
      dither,
      eye: clouds.eye,
      sun: sky.skySun,
      sunLight: sky.sunDirect,
      moon: sky.skyMoon,
      moonLight: sky.moonLight,
      skyAmbient: sky.skyLight.rgb.mul(invPi),
      skySide: sky.skySideLight.rgb.mul(invPi),
      skyAnti: sky.skyAntiLight.rgb.mul(invPi),
      groundAmbient: sky.groundLight.rgb.mul(invPi),
      skyDirCol,
      auroraUnder,
      cloudFlashPos,
      tornadoVortex: torVortex,
      haze: float(HazeDepth / Math.max(viewDistance, 15000)),
      sphereRadius: sky.sphereRadius,
      airSea: sky.airSea,
      solarEclipse: sky.solarEclipse,
      ...cloudArgs(clouds),
    });
  })();

  const resolve = new NodeMaterial();
  resolve.fragmentNode = Fn(() => {
    const maxFull = max(fullSize.sub(1), vec2(0));
    const halfPx = ivec2(clamp(floor(screenCoordinate.xy), vec2(0), max(aoSize.sub(1), vec2(0))));
    const rayAt = min(vec2(halfPx).mul(2), maxFull).add(0.5).div(fullSize);
    return resolveNode({
      at: uv(), direction: direction(rayAt), marched: marchedNode, remembered: rememberedNode, linear: sampler(marchedNode),
      halfDepthTex: halfDepthNode, halfSize: aoSize, fullSize, pastClip,
      pastMoved, eye: clouds.eye, datum: clouds.datum, range0: clouds.ranges[0], range1: clouds.ranges[1], range2: clouds.ranges[2],
      texel, persistence,
    });
  })();

  const uwCloudShade = shadow.clouds;
  const uwCloudMap0 = uwCloudShade ? texture(uwCloudShade.maps[0]) : clouds.levels;
  const uwCloudMap1 = uwCloudShade ? texture(uwCloudShade.maps[1]) : clouds.levels;
  const uwCloudPlace0 = uwCloudShade ? uwCloudShade.places[0] : uniform(new Vector4(0, 0, 0, 0));
  const uwCloudPlace1 = uwCloudShade ? uwCloudShade.places[1] : uniform(new Vector4(0, 0, 0, 0));
  const uwCloudBeyond = uwCloudShade ? uwCloudShade.beyond : uniform(1);

  // Shared finalization path: applies GTAO + 1-bounce SSGI, optional cloud composite, ocular solar glare,
  // and optional tornado + underwater optics. Keeping lean variants (`withExtras = false`) free of the 700+ LOC
  // underwater & tornado raymarch shaders dramatically improves full-res GPU VGPR occupancy on ~98% of frames!
  const buildOutput = (withClouds: boolean, withExtras: boolean) => Fn(() => {
    const at = uv();
    const rawColor = fxaaHdrNode({
      sceneTex: sceneNode,
      linear: sampler(sceneNode),
      at,
      invFull: invFullSize,
    }) as Node<"vec3">;

    let sceneWithClouds: Node<"vec3">;
    let shadedForWater: Node<"vec3"> = rawColor;
    if (withClouds) {
      if (withExtras) {
        // When underwater straddling is possible, keep `shadedForWater` (pre-cloud) separate for submerged pixels.
        shadedForWater = gtaoApplyNode({
          color: rawColor,
          at,
          gtaoTex: aoBlurNode,
          depthTex: depthNode,
          halfDepthTex: halfDepthNode,
          near,
          far,
          fullSize,
          aoSize,
          plain: sky.plain,
          refLum: sky.refLuminance,
        }) as Node<"vec3">;
        const ownLin = ahead(at);
        const own = log2(max(ownLin, 0.01));
        const isSkyPix = ownLin.greaterThanEqual(far.mul(0.99));
        const maxHalfF = max(marchSize.sub(1), vec2(0));
        const place = at.mul(fullSize).sub(0.5).mul(0.5);
        const corner = floor(place);
        const part = place.sub(corner);
        const cloud = vec4(0).toVar();
        const total = float(0).toVar();
        for (const [x, y] of [[0, 0], [1, 0], [0, 1], [1, 1]]) {
          const offset = vec2(x, y);
          const hSF = clamp(corner.add(offset), vec2(0), maxHalfF);
          const hS = ivec2(hSF);
          const zSLin = textureLoad(depthHalf.texture, hS).x;
          const share = mix(part.oneMinus(), part, offset);
          const behindFg = isSkyPix.not().and(zSLin.greaterThan(ownLin.mul(1.25)));
          const weight = select(behindFg, float(0), share.x.mul(share.y).div(abs(log2(max(zSLin, 0.01)).sub(own)).mul(overSpread).add(0.0005)));
          cloud.addAssign(shownNode.sample(hSF.add(0.5).div(marchSize)).level(float(0)).mul(weight));
          total.addAssign(weight);
        }
        const over = select(total.greaterThan(1e-5), cloud.div(max(total, 1e-6)), vec4(0, 0, 0, 1));
        sceneWithClouds = shadedForWater.mul(over.a).add(over.rgb);
      } else {
        // Dry cloudy frames: fused GTAO + cloud bilateral upsample shares exact halfDepthTex (DREV-042).
        const merged = gtaoCloudApplyNode({
          color: rawColor,
          at,
          gtaoTex: aoBlurNode,
          cloudTex: shownNode,
          depthTex: depthNode,
          halfDepthTex: halfDepthNode,
          near,
          far,
          fullSize,
          halfSize: aoSize,
          overSpread,
          plain: sky.plain,
          refLum: sky.refLuminance,
        }) as Node<"vec4">;
        sceneWithClouds = merged.rgb;
      }
    } else {
      shadedForWater = gtaoApplyNode({
        color: rawColor,
        at,
        gtaoTex: aoBlurNode,
        depthTex: depthNode,
        halfDepthTex: halfDepthNode,
        near,
        far,
        fullSize,
        aoSize,
        plain: sky.plain,
        refLum: sky.refLuminance,
      }) as Node<"vec3">;
      sceneWithClouds = shadedForWater;
    }

    const rayDir = direction(at);
    const sceneDist = ahead(at).mul(viewRay(at).length());
    const withTornado = withExtras
      ? (tornadoMarchNode({
          baseColor: sceneWithClouds,
          camWorld: clouds.eye,
          direction: rayDir,
          sceneDist,
          basePos: torBase,
          funnelMeta: torMeta,
          spinMeta: torSpin,
          lifeMeta: torLife,
          tornadoVortex: torVortex,
          sunDir: sky.sunDirection,
          sunLight: sky.sunLight,
          skyLight: sky.skyLight,
          skySide: sky.skySideLight,
          groundLight: sky.groundLight,
          airVeil: sky.airVeil,
          sphereRadius: sky.sphereRadius,
          hasClouds: float(withClouds ? 1 : 0),
          ...cloudArgs(clouds),
        }) as Node<"vec3">)
      : sceneWithClouds;

    // Fast depth-aware bilateral upsample of 0.25x volumetric fog & crepuscular god-rays (reuses raw reversed-Z
    // depth comparison without 4x perspectiveDepthToViewZ + log2 calls in compose!).
    const fogOut = vec4(0, 0, 0, 1).toVar();
    If(fogPass.activeNode.greaterThan(0.5), () => {
      const ownD = texture(depth, at).x;
      const fPlace = at.mul(fogPass.sizeNode).sub(0.5);
      const fCorner = floor(fPlace);
      const fPart = fPlace.sub(fCorner);
      const fSum = vec4(0).toVar();
      const fWeight = float(0).toVar();
      for (const [x, y] of [[0, 0], [1, 0], [0, 1], [1, 1]]) {
        const offset = vec2(x, y);
        const there = fCorner.add(offset).add(0.5).div(fogPass.sizeNode);
        const share = mix(fPart.oneMinus(), fPart, offset);
        const nD = texture(depth, there).x;
        const relDiff = abs(nD.sub(ownD)).div(max(min(ownD, nD), 1e-5));
        const w = share.x.mul(share.y).div(relDiff.mul(1.8).add(0.02));
        fSum.addAssign(fogPass.textureNode.sample(there).level(float(0)).mul(w));
        fWeight.addAssign(w);
      }
      fogOut.assign(fSum.div(max(fWeight, 1e-6)));
    });
    const foggedColor = withTornado.mul(fogOut.a).add(fogOut.rgb);
    const rainbowed = rainbowNode({
      baseColor: foggedColor,
      direction: rayDir,
      sunDir: sky.skySun,
      sunColor: sky.sunDisc,
      sceneDist,
      rainbowParams,
    }) as Node<"vec3">;
    const airColor = solarGlareNode({
      baseColor: rainbowed,
      at,
      depthTex: depthNode,
      cloudTex: shownNode,
      fogTex: fogPass.textureNode,
      linear: sampler(shownNode),
      fullSize,
      sunScreen,
      ocularState,
      bleach0: bleachSpots[0],
      bleach1: bleachSpots[1],
      bleach2: bleachSpots[2],
      bleach3: bleachSpots[3],
      bleach4: bleachSpots[4],
      bleach5: bleachSpots[5],
      sunColor: sky.sunDisc,
      aspect: viewAspect,
      hasClouds: float(withClouds ? 1 : 0),
      hasFog: fogPass.activeNode,
    }) as Node<"vec3">;
    if (!withExtras) return vec4(airColor, 1);

    // Only sample LevelHeights when actually straddling the ocean waterline (`waterMode == 1 && eyeDepth <= 0.65`).
    const shoreInfo = vec4(80, 0, 0, 0).toVar();
    If(waterMeta.w.greaterThan(0.5).and(waterMeta.w.lessThan(1.5)).and(waterMeta.y.lessThanEqual(0.65)), () => {
      const vRay = viewRay(at);
      const nearWorldXZ = eyeWorld.xz.add(camForward.xz.add(camRight.xz.mul(vRay.x)).add(camUp.xz.mul(vRay.y)).mul(near.mul(1.06)));
      const nearRenderXZ = nearWorldXZ.sub(waves.waveOrigin.xz);
      shoreInfo.assign(sampleShoreField(land, levels, nearRenderXZ, waves.waveMeta.w.add(waves.waveMeta.y)));
    });
    const submergedColor = underwaterNode({
      airColor,
      waterColor: shadedForWater,
      sceneTex: sceneNode,
      linear: sampler(sceneNode),
      at,
      depthTex: depthNode,
      fullSize,
      near,
      far,
      lens,
      camRight,
      camUp,
      camForward,
      eyeWorld,
      renderOrigin: waves.waveOrigin.xyz,
      waterMeta,
      blurMeta,
      shoreInfo,
      waveTex,
      waveMeta: waves.waveMeta,
      waveStats: waves.waveStats,
      waterAbsorb: waves.waterAbsorb,
      waterScatter: waves.waterScatter,
      sunDir: uwSunDir,
      sunColor: uwSunColor,
      skyLight: sky.skyLight,
      auroraUnder,
      flashOrigin: sky.flashOrigin,
      flashDir: sky.flashDir,
      flashCone: sky.flashCone,
      shadowMap0: texture(shadow.maps[0]),
      shadowMap1: texture(shadow.maps[1]),
      shadowMap2: texture(shadow.maps[2]),
      shadowMap3: texture(shadow.maps[3]),
      shadowCmp: samplerComparison(shadow.maps[0]),
      shadowMat0: shadow.matrices.element(0) as unknown as Node<"mat4">,
      shadowMat1: shadow.matrices.element(1) as unknown as Node<"mat4">,
      shadowMat2: shadow.matrices.element(2) as unknown as Node<"mat4">,
      shadowMat3: shadow.matrices.element(3) as unknown as Node<"mat4">,
      shadowSq0: shadow.squares.element(0),
      shadowSq1: shadow.squares.element(1),
      shadowSq2: shadow.squares.element(2),
      shadowSq3: shadow.squares.element(3),
      shadowRay0: shadow.rays.element(0),
      shadowRay1: shadow.rays.element(1),
      shadowRay2: shadow.rays.element(2),
      shadowRay3: shadow.rays.element(3),
      cloudMap0: uwCloudMap0,
      cloudMap1: uwCloudMap1,
      cloudSamp: sampler(uwCloudMap0),
      cloudPlace0: uwCloudPlace0,
      cloudPlace1: uwCloudPlace1,
      cloudBeyond: uwCloudBeyond,
      px: screenCoordinate.xy,
    }) as Node<"vec3">;
    return vec4(submergedColor, 1);
  })();

  const composeLean = new NodeMaterial();
  composeLean.fragmentNode = buildOutput(true, false);
  const composeFull = new NodeMaterial();
  composeFull.fragmentNode = buildOutput(true, true);
  const copyLean = new NodeMaterial();
  copyLean.fragmentNode = buildOutput(false, false);
  const copyFull = new NodeMaterial();
  copyFull.fragmentNode = buildOutput(false, true);

  const quad = new QuadMesh(march);
  const size = new Vector2();
  const turned = new Matrix4();
  const clip = new Matrix4();
  const lastEye = new Vector3();
  const sunView = new Vector3();
  const sunClip = new Vector4();
  let frames = 0;
  let current = 0;
  let wasSubmerged = false;
  let diveBlur = 0;
  let emergeBlur = 0;
  let lastFinishMs = 0;
  let lastFlashStrength = 0;
  let uwSunInit = false;
  let uwRayGain = 1;
  let ocularSquint = 0;
  const retinaPool = Array.from({ length: 6 }, () => ({ x: 0.5, y: 0.5, strength: 0, age: 0 }));
  const uwTargetCol = new Vector3();

  function draw(renderer: WebGPURenderer, material: NodeMaterial, target: RenderTarget | null) {
    quad.material = material;
    renderer.setRenderTarget(target);
    quad.render(renderer);
  }

  return {
    scene(renderer: WebGPURenderer, view: Scene, camera: PerspectiveCamera) {
      renderer.getDrawingBufferSize(size);
      if (scene.width !== size.x || scene.height !== size.y) {
        scene.setSize(size.x, size.y);
        fullSize.value.set(size.x, size.y);
        invFullSize.value.set(1 / Math.max(1, size.x), 1 / Math.max(1, size.y));
        const mw = Math.max(1, Math.round(size.x * MarchScale));
        const mh = Math.max(1, Math.round(size.y * MarchScale));
        for (const each of [marched, ...memory]) each.setSize(mw, mh);
        texel.value.set(1 / mw, 1 / mh);
        marchSize.value.set(mw, mh);

        const aw = Math.max(1, Math.round(size.x * AoScale));
        const ah = Math.max(1, Math.round(size.y * AoScale));
        depthHalf.setSize(aw, ah);
        aoRaw.setSize(aw, ah);
        aoBlur.setSize(aw, ah);
        aoSize.value.set(aw, ah);
        aoTexel.value.set(1 / aw, 1 / ah);
        fogPass.resize(size.x, size.y);
        frames = 0;
      }
      renderer.setRenderTarget(scene);
      renderer.render(view, camera);
    },
    finish(
      renderer: WebGPURenderer,
      camera: PerspectiveCamera,
      eye: Vector3,
      cloudy: boolean,
      waterMode = 0,
      flatWaterY = -1e9,
      eyeDepthCenter = -10,
      waveTime = 0,
      auroraGlow: readonly [number, number, number, number] = [0, 0, 0, 0],
      fog?: {
        state: FogState;
        origin: Vector3;
        windX: number;
        windZ: number;
        lightningFlash?: number;
        cloudFlashPos?: readonly [number, number, number, number];
        rainbow?: readonly [number, number, number, number];
        sunOpen?: number;
      },
    ) {
      near.value = camera.near;
      far.value = camera.far;
      overSpread.value = 1 / Math.log2(camera.far);
      const tangent = Math.tan(camera.fov * Math.PI / 360);
      camera.updateMatrixWorld();
      turn.value.copy(camera.matrixWorld);
      const m = camera.matrixWorld.elements;
      camRight.value.set(m[0], m[1], m[2]).normalize();
      camUp.value.set(m[4], m[5], m[6]).normalize();
      camForward.value.set(-m[8], -m[9], -m[10]).normalize();
      eyeWorld.value.copy(eye);
      lens.value.set(tangent * camera.aspect, tangent);
      viewAspect.value = camera.aspect;
      jitter.value = (frames * 0.61803398875) % 1;

      const activeWater = sky.plain.value < 0.5 ? waterMode : 0;
      const nowMs = performance.now();
      const stepDt = lastFinishMs > 0 ? Math.min(0.1, Math.max(0.001, (nowMs - lastFinishMs) / 1000)) : 0.016;
      lastFinishMs = nowMs;

      // Bidirectional vision transition blur: crossing the surface IN blurs the submerged view (~0.55 s focus),
      // crossing OUT leaves a thin water film sheeting smoothly off your eyes (~0.85 s clear).
      const nowSubmerged = activeWater > 0 && eyeDepthCenter > 0.01;
      if (nowSubmerged && !wasSubmerged) {
        diveBlur = Math.max(diveBlur, 0.95);
      } else if (!nowSubmerged && wasSubmerged) {
        emergeBlur = Math.max(emergeBlur, 0.95);
      }
      wasSubmerged = nowSubmerged;
      if (activeWater > 0 && Math.abs(eyeDepthCenter) < 0.16) {
        // Gentle continuous partial blur while bobbing right on the wave line.
        diveBlur = Math.max(diveBlur, 0.45);
      }
      diveBlur *= Math.exp(-stepDt * 3.1);
      emergeBlur *= Math.exp(-stepDt * 2.0);
      if (diveBlur < 0.004) diveBlur = 0;
      if (emergeBlur < 0.004) emergeBlur = 0;

      // Smoothly glide & cross-fade underwater light direction/intensity across time skips and celestial handovers:
      // - Small/continuous changes (<= 17°, including ×1..×86400 timelapse and +1h dial steps): glide direction & color smoothly.
      // - Large discrete jumps (> 17°, e.g., multi-hour clock click or instant teleport): snap direction to match the
      //   re-rendered terrain/cloud shadow maps (zero cliff-shadow ghosts) and bloom shafts smoothly in from 0 -> 1.
      const targetDir = sky.sunDirection.value;
      uwTargetCol.set(sky.sunLight.value.r, sky.sunLight.value.g, sky.sunLight.value.b);
      if (!uwSunInit) {
        uwSunDir.value.copy(targetDir);
        uwSunColor.value.copy(uwTargetCol);
        uwRayGain = 1;
        uwSunInit = true;
      } else {
        const ang = uwSunDir.value.angleTo(targetDir);
        if (ang > 0.30) {
          uwSunDir.value.copy(targetDir);
          uwSunColor.value.copy(uwTargetCol);
          uwRayGain = 0;
        } else {
          const dirBlend = 1 - Math.exp(-stepDt * 7.5);
          const colBlend = 1 - Math.exp(-stepDt * 6.0);
          if (ang > 1e-5) {
            uwSunDir.value.lerp(targetDir, dirBlend).normalize();
          } else {
            uwSunDir.value.copy(targetDir);
          }
          uwSunColor.value.lerp(uwTargetCol, colBlend);
          uwRayGain += (1 - uwRayGain) * (1 - Math.exp(-stepDt * 4.5));
          if (uwRayGain > 0.996) uwRayGain = 1;
        }
      }

      // Only skip clouds & solar glare globally once the entire near plane is deeply submerged (> 65 cm below waves);
      // when straddling the waterline, clouds & glare run for the air half while underwater pixels mask them out!
      const deepSubmerged = activeWater > 0 && eyeDepthCenter > 0.65;
      waterMeta.value.set(flatWaterY, Math.max(0, eyeDepthCenter), waveTime, activeWater);
      blurMeta.value.set(diveBlur, emergeBlur, camera.aspect, uwRayGain);
      auroraUnder.value.set(auroraGlow[0], auroraGlow[1], auroraGlow[2], auroraGlow[3]);
      const fp = fog?.cloudFlashPos;
      if (fp && !deepSubmerged && sky.plain.value < 0.5) {
        cloudFlashPos.value.set(fp[0], fp[1], fp[2], fp[3]);
      } else {
        cloudFlashPos.value.set(0, 0, 0, 0);
      }
      const rb = fog?.rainbow;
      if (rb && !deepSubmerged && sky.plain.value < 0.5) {
        rainbowParams.value.set(rb[0], rb[1], rb[2], rb[3]);
      } else {
        rainbowParams.value.set(0, 0, 1, 0);
      }

      // Project the Sun direction into screen UV for depth-occluded ocular veiling glare (disabled when deeply underwater).
      const sunDir = sky.skySun.value;
      sunView.copy(sunDir).transformDirection(camera.matrixWorldInverse);
      const cosForward = -sunView.z;
      const sunLum = 0.2126 * sky.sunDisc.value.r + 0.7152 * sky.sunDisc.value.g + 0.0722 * sky.sunDisc.value.b;
      const glareStrength = deepSubmerged || sky.plain.value > 0.5 || sunDir.y <= -0.015
        ? 0
        : Math.min(1.6, sunLum * 0.58) * Math.max(0, 1 - sky.solarEclipse.value) * Math.min(1, Math.max(0, (sunDir.y + 0.015) / 0.06));
      if (cosForward > 0.1 && glareStrength > 0.001) {
        sunClip.set(sunView.x, sunView.y, sunView.z, 1).applyMatrix4(camera.projectionMatrix);
        const invW = 1 / Math.max(sunClip.w, 1e-5);
        sunScreen.value.set(sunClip.x * invW * 0.5 + 0.5, 0.5 - sunClip.y * invW * 0.5, cosForward, glareStrength);
      } else {
        sunScreen.value.set(0.5, 0.5, -1, 0);
      }

      // Physiological eyelid squint + 6-spot multi-dot retinal photobleaching pool when staring into a bright high Sun.
      // Low red sunrises/sunsets (sunDir.y <= 0.08), heavy clouds, eclipses, caves, and plain mode stay comfortable.
      const sunOpen = fog?.sunOpen ?? 0;
      const highSunGate = Math.min(1, Math.max(0, (sunDir.y - 0.08) / 0.14));
      const directGate = Math.min(1, Math.max(0, (cosForward - 0.86) / 0.11));
      const lumGate = Math.min(1, Math.max(0, (sunLum - 0.35) / 0.65));
      const stareDrive = deepSubmerged || sky.plain.value > 0.5
        ? 0
        : sunOpen * highSunGate * directGate * lumGate;
      const squintRate = stareDrive > ocularSquint ? (1 / 0.45) : (1 / 0.42);
      ocularSquint += (stareDrive - ocularSquint) * (1 - Math.exp(-stepDt * squintRate));
      if (ocularSquint < 1e-4) ocularSquint = 0;

      // Stamp & charge independent retinal spots so repeated glances across the Sun accumulate multiple floating dots!
      const sx = sunScreen.value.x;
      const sy = sunScreen.value.y;
      const sunOnRetina = stareDrive > 0.16 && sx > 0.06 && sx < 0.94 && sy > 0.06 && sy < 0.94;
      let activeIdx = -1;
      if (sunOnRetina) {
        let bestDist = 0.055;
        for (let i = 0; i < retinaPool.length; i++) {
          const sp = retinaPool[i];
          if (sp.strength <= 0.001) continue;
          const d = Math.hypot((sp.x - sx) * camera.aspect, sp.y - sy);
          if (d < bestDist) {
            bestDist = d;
            activeIdx = i;
          }
        }
        if (activeIdx < 0) {
          let weakest = Infinity;
          for (let i = 0; i < retinaPool.length; i++) {
            if (retinaPool[i].strength < weakest) {
              weakest = retinaPool[i].strength;
              activeIdx = i;
            }
          }
          retinaPool[activeIdx].x = sx;
          retinaPool[activeIdx].y = sy;
          retinaPool[activeIdx].strength = 0;
          retinaPool[activeIdx].age = 0;
        }
      }
      let maxBleach = 0;
      for (let i = 0; i < retinaPool.length; i++) {
        const sp = retinaPool[i];
        if (i === activeIdx) {
          const target = Math.min(0.95, stareDrive * 0.98);
          if (target > sp.strength) {
            sp.strength += (target - sp.strength) * (1 - Math.exp(-stepDt / 0.45));
          }
          sp.age = Math.max(0, sp.age - stepDt * 2.5);
        } else if (sp.strength > 0) {
          sp.strength *= Math.exp(-stepDt / 7.5);
          sp.age += stepDt;
          if (sp.strength < 0.002) {
            sp.strength = 0;
            sp.age = 0;
          }
        }
        if (sp.strength > maxBleach) maxBleach = sp.strength;
        bleachSpots[i].value.set(sp.x, sp.y, sp.strength, sp.age);
      }
      ocularState.value.set(ocularSquint, maxBleach, 0, 0);

      // Extract shared half-res linear depth ONCE, then run half-res GTAO + 1-bounce SSGI and bilateral denoise.
      draw(renderer, depthDownPass, depthHalf);
      draw(renderer, gtaoPass, aoRaw);
      draw(renderer, gtaoFilter, aoBlur);

      // Update & render 0.25x physically-driven volumetric valley/dust fog & crepuscular god-rays (skips when inactive).
      if (fog) {
        fogPass.update(
          camera.matrixWorld, fog.origin, fog.state, fog.windX, fog.windZ, stepDt, deepSubmerged,
          fog.lightningFlash ?? 0,
        );
        fogPass.render(renderer);
      }

      const needsExtras = activeWater > 0 || emergeBlur > 0.005 || torMeta.value.w > 0.01;
      if (!cloudy || deepSubmerged) {
        frames = 0;
        draw(renderer, needsExtras ? copyFull : copyLean, null);
        return;
      }
      const moved = pastMoved.value.set(eye.x - lastEye.x, eye.y - lastEye.y, eye.z - lastEye.z, 0);
      lastEye.copy(eye);
      // Drop temporal history cleanly when a lightning flash spikes or extinguishes so turning the camera
      // never leaves stepped bright rectangles trailing across the viewport border!
      const flashNow = cloudFlashPos.value.w;
      const flashDelta = Math.abs(flashNow - lastFlashStrength);
      lastFlashStrength = flashNow;
      const flashDrop = flashDelta > 0.02 ? Math.min(1, flashDelta * 5.0) : 0;
      persistence.value = frames === 0 ? 0 : Persistence * (1 - flashDrop);
      turned.copy(camera.matrixWorldInverse).setPosition(0, 0, 0);
      const lensNow = turned.premultiply(camera.projectionMatrix);
      pastClip.value.copy(frames === 0 ? lensNow : clip);
      moved.applyMatrix4(pastClip.value);
      clip.copy(lensNow);
      draw(renderer, march, marched);
      rememberedNode.value = memory[current].texture;
      current = 1 - current;
      draw(renderer, resolve, memory[current]);
      shownNode.value = memory[current].texture;
      frames++;
      draw(renderer, needsExtras ? composeFull : composeLean, null);
    },
    // Isolated per-pass submission helpers used ONLY by `CubeScene.bench` to profile GPU time per render pass.
    drawGtao(renderer: WebGPURenderer) {
      draw(renderer, depthDownPass, depthHalf);
      draw(renderer, gtaoPass, aoRaw);
      draw(renderer, gtaoFilter, aoBlur);
    },
    drawFog(renderer: WebGPURenderer) {
      fogPass.render(renderer);
    },
    drawCloudMarch(renderer: WebGPURenderer) {
      draw(renderer, march, marched);
      draw(renderer, resolve, memory[current]);
    },
    drawCompose(renderer: WebGPURenderer, cloudy: boolean) {
      draw(renderer, cloudy ? composeLean : copyLean, null);
    },
    forget() {
      frames = 0;
      fogPass.forget();
    },
    dispose() {
      fogPass.dispose();
      for (const each of [
        scene, depthHalf, marched, ...memory, aoRaw, aoBlur, depthDownPass, gtaoPass, gtaoFilter, march, resolve,
        composeLean, composeFull, copyLean, copyFull, depth,
      ]) {
        each.dispose();
      }
    },
  };
}

export type CloudPass = ReturnType<typeof createCloudPass>;
