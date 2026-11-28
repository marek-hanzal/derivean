// Cohesive physically-driven volumetric fog & crepuscular god-rays pass (~125 lines):
// Owns the 0.25x half-float volumetric raymarch target, depth-aware 5-tap cross-bilateral denoise target,
// wind-advected 3D wisp drift, and smooth valley-floor easing driven by C++ weather state.
import {
  HalfFloatType, LinearFilter, type Matrix4, type Node, NodeMaterial, QuadMesh, RenderTarget,
  Vector2, Vector3, Vector4, type WebGPURenderer,
} from "three/webgpu";
import {
  Fn, dot, float, fract, sampler, samplerComparison, screenCoordinate, texture, uniform, uv, vec2, vec3, vec4,
} from "three/tsl";
import type { CloudNodes } from "../../clouds/type/CloudNodes";
import type { ShadowNodes } from "../../shadow/type/ShadowNodes";
import type { FogState } from "../fn/fogModel";
import { volumetricFogBlurNode, volumetricFogNode } from "../fn/volumetricFog";
import type { SkyNodes } from "../type/SkyNodes";

const FogScale = 0.25;

function fogTarget() {
  const target = new RenderTarget(1, 1, { type: HalfFloatType, depthBuffer: false });
  target.texture.minFilter = target.texture.magFilter = LinearFilter;
  return target;
}

export interface FogPassInputs {
  sky: SkyNodes;
  clouds: CloudNodes;
  shadow: ShadowNodes;
  halfDepthNode: ReturnType<typeof texture>;
  far: Node<"float">;
  lens: Node<"vec2">;
  turn: Node<"mat4">;
  halfSize: Node<"vec2">;
  auroraUnder: Node<"vec4">;
}

export function createFogPass(inputs: FogPassInputs) {
  const { sky, clouds, shadow, halfDepthNode, far, lens, turn, halfSize, auroraUnder } = inputs;
  const raw = fogTarget();
  const blur = fogTarget();
  const rawNode = texture(raw.texture);
  const blurNode = texture(blur.texture);

  const camRender = uniform(new Vector3());
  const fogParams = uniform(new Vector4(0, 120, 0, 0));
  const fogDrift = uniform(new Vector4(0, 0, 0, 3400));
  const fogTint = uniform(new Vector4(1, 1, 1, 0));
  const fogSize = uniform(new Vector2(1, 1));
  const fogTexel = uniform(new Vector2(1, 1));
  const fogActive = uniform(0);

  const viewRay = (at: Node<"vec2">) => vec3(at.x.mul(2).sub(1).mul(lens.x), at.y.mul(-2).add(1).mul(lens.y), -1);

  const cloudShade = shadow.clouds;
  const cloudMap0 = cloudShade ? texture(cloudShade.maps[0]) : clouds.levels;
  const cloudMap1 = cloudShade ? texture(cloudShade.maps[1]) : clouds.levels;
  const cloudPlace0 = cloudShade ? cloudShade.places[0] : uniform(new Vector4(0, 0, 0, 0));
  const cloudPlace1 = cloudShade ? cloudShade.places[1] : uniform(new Vector4(0, 0, 0, 0));
  const cloudBeyond = cloudShade ? cloudShade.beyond : uniform(1);

  const marchMat = new NodeMaterial();
  marchMat.fragmentNode = Fn(() => {
    const at = uv();
    const ray = viewRay(at);
    const dir = turn.mul(vec4(ray.normalize(), 0)).xyz;
    // Pure static spatial Interleaved Gradient Noise (no per-frame temporal jitter on an unaccumulated 0.25x pass,
    // eliminating 60 Hz quarter-res flickering across terrain, valleys, and crepuscular rays!).
    const dither = fract(float(52.9829189).mul(fract(dot(screenCoordinate.xy, vec2(0.06711056, 0.00583715)))));
    return volumetricFogNode({
      at,
      direction: dir,
      rayLen: ray.length(),
      camRender,
      halfDepthTex: halfDepthNode,
      halfSize,
      far,
      dither,
      sphereRadius: sky.sphereRadius,
      airSea: sky.airSea,
      fogParams,
      fogDrift,
      fogTint,
      sunDir: sky.sunDirection,
      skySunY: sky.skySun.y,
      sunLight: sky.sunLight,
      skyAmbient: sky.skyLight,
      skySide: sky.skySideLight,
      skyAnti: sky.skyAntiLight,
      skyGlow: sky.skyGlow,
      auroraUnder,
      shapes: clouds.shapes,
      repeatSamp: sampler(clouds.shapes),
      shadowMap1: texture(shadow.maps[1]),
      shadowMap2: texture(shadow.maps[2]),
      shadowMap3: texture(shadow.maps[3]),
      shadowCmp: samplerComparison(shadow.maps[1]),
      shadowMat1: shadow.matrices.element(1) as unknown as Node<"mat4">,
      shadowMat2: shadow.matrices.element(2) as unknown as Node<"mat4">,
      shadowMat3: shadow.matrices.element(3) as unknown as Node<"mat4">,
      shadowSq1: shadow.squares.element(1),
      shadowSq2: shadow.squares.element(2),
      shadowSq3: shadow.squares.element(3),
      shadowRay1: shadow.rays.element(1),
      shadowRay2: shadow.rays.element(2),
      shadowRay3: shadow.rays.element(3),
      cloudMap0,
      cloudMap1,
      cloudSamp: sampler(cloudMap0),
      cloudPlace0,
      cloudPlace1,
      cloudBeyond,
    });
  })();

  const blurMat = new NodeMaterial();
  blurMat.fragmentNode = volumetricFogBlurNode({
    at: uv(),
    rawTex: rawNode,
    halfDepthTex: halfDepthNode,
    linear: sampler(rawNode),
    far,
    halfSize,
    texel: fogTexel,
  });

  const quad = new QuadMesh(marchMat);
  let driftX = 0;
  let driftY = 0;
  let driftZ = 0;
  let smoothFloor: number | undefined;
  let smoothValley = 0;
  let smoothAir = 0;
  let enabled = false;

  function draw(renderer: WebGPURenderer, mat: NodeMaterial, target: RenderTarget) {
    quad.material = mat;
    renderer.setRenderTarget(target);
    quad.render(renderer);
  }

  return {
    textureNode: blurNode,
    sizeNode: fogSize,
    activeNode: fogActive,
    resize(width: number, height: number) {
      const fw = Math.max(1, Math.round(width * FogScale));
      const fh = Math.max(1, Math.round(height * FogScale));
      raw.setSize(fw, fh);
      blur.setSize(fw, fh);
      fogSize.value.set(fw, fh);
      fogTexel.value.set(1 / fw, 1 / fh);
    },
    update(
      cameraMatrixWorld: Matrix4,
      origin: Vector3,
      state: FogState,
      windX: number,
      windZ: number,
      dt: number,
      deepSubmerged: boolean,
      lightningFlash = 0,
    ) {
      const m = cameraMatrixWorld.elements;
      camRender.value.set(m[12], m[13], m[14]);
      const rate = 1 - Math.exp(-dt * 1.8);
      if (smoothFloor === undefined || Math.abs(state.floorWorldY - smoothFloor) > 120) {
        smoothFloor = state.floorWorldY;
        smoothValley = state.valleySigma;
        smoothAir = state.airSigma;
      } else {
        smoothFloor += (state.floorWorldY - smoothFloor) * rate;
        smoothValley += (state.valleySigma - smoothValley) * rate;
        smoothAir += (state.airSigma - smoothAir) * rate;
      }
      // Subtle 3D wind advection wrapped in [0, 1) + floating-origin XZ offset so 3D wisps never pop on rebase!
      driftX = (driftX - windX * dt / 950) % 1;
      driftY = (driftY - 0.35 * dt / 950) % 1;
      driftZ = (driftZ - windZ * dt / 950) % 1;
      if (driftX < 0) driftX += 1;
      if (driftY < 0) driftY += 1;
      if (driftZ < 0) driftZ += 1;
      const ox = ((origin.x / 950) % 1 + 1) % 1;
      const oy = ((origin.y / 950) % 1 + 1) % 1;
      const oz = ((origin.z / 950) % 1 + 1) % 1;

      enabled = state.active && !deepSubmerged && (smoothValley + smoothAir) > 1e-6;
      fogActive.value = enabled ? 1 : 0;
      fogParams.value.set(smoothValley, state.valleyScaleH, smoothAir, smoothFloor - origin.y);
      fogDrift.value.set((driftX + ox) % 1, (driftY + oy) % 1, (driftZ + oz) % 1, state.maxRange);
      fogTint.value.set(state.tint[0], state.tint[1], state.tint[2], lightningFlash);
    },
    render(renderer: WebGPURenderer) {
      if (!enabled) return;
      draw(renderer, marchMat, raw);
      draw(renderer, blurMat, blur);
    },
    forget() {
      smoothFloor = undefined;
    },
    dispose() {
      for (const each of [raw, blur, marchMat, blurMat]) each.dispose();
    },
  };
}

export type FogPass = ReturnType<typeof createFogPass>;
