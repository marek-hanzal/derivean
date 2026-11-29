// Cohesive WebGPU 3D globe map surface (~380 lines): owns the canvas swapchain, shared Milky Way binding,
// instanced BSC5 star/planet buffer, icosahedral planet mesh buffer with terrain diagnostics, and three-pass orbital frame render.
/// <reference types="@webgpu/types" />
import type { CelestialFrame, GlobalWeatherMap, Point, SphereWorldInfo } from "../../../contract/GameBridge";
import { loadBsc5Catalogue } from "../../sky/fn/bsc5";
import { getMilkyWayTexture } from "../../sky/fn/skyAssets";
import { bvToLinearRgb } from "../../sky/fn/starColor";
import { GlobeFovY, writeViewProjection } from "../fn/globeMath";
import { GlobeMeshWgsl, GlobeStarsWgsl, GlobeUniformBytes, SpaceBackdropWgsl } from "../fn/globeShader";
import type { Extent, GlobeInspectorState, GlobeView } from "../type/GlobeView";

const TanHalfFov = Math.tan(GlobeFovY * 0.5);
const PlanetCount = 7;

// WebGPU renderer for the interactive 3D planet globe map on its own canvas using the scene's GPUDevice.
// Draws the 8K NASA/GSFC SVS #4851 (ESA Gaia DR2, bright foreground Hipparcos/Tycho stars omitted) Milky Way +
// 9,096 Yale BSC5 J2000 stars + 7 Standish planets rotated to the live S2 epoch behind the icosahedral planet mesh.
export function createGlobeSurface(
  canvas: HTMLCanvasElement,
  device: GPUDevice,
  failed: (error: unknown) => void,
  sharedMilkyWay?: () => GPUTexture | undefined,
) {
  const context = canvas.getContext("webgpu");
  if (!context) throw new Error("The globe map needs a WebGPU canvas");
  const format = navigator.gpu.getPreferredCanvasFormat();
  context.configure({ device, format, alphaMode: "opaque" });

  let broken = false;
  let disposed = false;
  device.pushErrorScope("validation");

  const uniformLayout = device.createBindGroupLayout({
    entries: [{ binding: 0, visibility: GPUShaderStage.VERTEX | GPUShaderStage.FRAGMENT, buffer: { type: "uniform" } }],
  });
  const spaceLayout = device.createBindGroupLayout({
    entries: [
      { binding: 0, visibility: GPUShaderStage.VERTEX | GPUShaderStage.FRAGMENT, buffer: { type: "uniform" } },
      { binding: 1, visibility: GPUShaderStage.FRAGMENT, texture: { sampleType: "float" } },
      { binding: 2, visibility: GPUShaderStage.FRAGMENT, sampler: { type: "filtering" } },
    ],
  });

  const spaceModule = device.createShaderModule({ label: "globe-space", code: SpaceBackdropWgsl });
  const spacePipeline = device.createRenderPipeline({
    label: "globe-space",
    layout: device.createPipelineLayout({ bindGroupLayouts: [spaceLayout] }),
    vertex: { module: spaceModule, entryPoint: "corner" },
    fragment: { module: spaceModule, entryPoint: "backdrop", targets: [{ format }] },
    depthStencil: { format: "depth24plus", depthWriteEnabled: false, depthCompare: "always" },
  });

  const starModule = device.createShaderModule({ label: "globe-stars", code: GlobeStarsWgsl });
  const starPipeline = device.createRenderPipeline({
    label: "globe-stars",
    layout: device.createPipelineLayout({ bindGroupLayouts: [uniformLayout] }),
    vertex: {
      module: starModule,
      entryPoint: "projectStar",
      buffers: [{
        arrayStride: 8 * 4,
        stepMode: "instance",
        attributes: [
          { shaderLocation: 0, offset: 0, format: "float32x4" },
          { shaderLocation: 1, offset: 16, format: "float32x4" },
        ],
      }],
    },
    fragment: {
      module: starModule,
      entryPoint: "shadeStar",
      targets: [{
        format,
        blend: {
          color: { srcFactor: "one", dstFactor: "one", operation: "add" },
          alpha: { srcFactor: "one", dstFactor: "one", operation: "add" },
        },
      }],
    },
    primitive: { topology: "triangle-list", cullMode: "none" },
    depthStencil: { format: "depth24plus", depthWriteEnabled: false, depthCompare: "always" },
  });

  const globeModule = device.createShaderModule({ label: "globe-mesh", code: GlobeMeshWgsl });
  const globePipeline = device.createRenderPipeline({
    label: "globe-mesh",
    layout: device.createPipelineLayout({ bindGroupLayouts: [spaceLayout] }),
    vertex: {
      module: globeModule,
      entryPoint: "project",
      buffers: [{
        arrayStride: 18 * 4,
        attributes: [
          { shaderLocation: 0, offset: 0, format: "float32x3" },
          { shaderLocation: 1, offset: 12, format: "float32x3" },
          { shaderLocation: 2, offset: 24, format: "float32x3" },
          { shaderLocation: 3, offset: 36, format: "float32" },
          { shaderLocation: 4, offset: 40, format: "float32" },
          { shaderLocation: 5, offset: 44, format: "float32x2" },
          { shaderLocation: 6, offset: 52, format: "float32x4" },
          { shaderLocation: 7, offset: 68, format: "float32" },
        ],
      }],
    },
    fragment: { module: globeModule, entryPoint: "shade", targets: [{ format }] },
    primitive: { topology: "triangle-list", cullMode: "none" },
    depthStencil: { format: "depth24plus", depthWriteEnabled: true, depthCompare: "less" },
  });

  void device.popErrorScope().then((error) => {
    if (!error || disposed) return;
    broken = true;
    failed(new Error(`Globe map shader: ${error.message}`));
  }).catch(() => { broken = true; });
  void device.lost.then(() => { broken = true; });

  const uniformBuffer = device.createBuffer({ size: GlobeUniformBytes, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST });
  const uniforms = new Float32Array(GlobeUniformBytes / 4);
  const uniformBindGroup = device.createBindGroup({
    layout: uniformLayout,
    entries: [{ binding: 0, resource: { buffer: uniformBuffer } }],
  });

  // Upload real Yale BSC5 stars + 7 planet slots once into an instanced GPU buffer.
  const cat = loadBsc5Catalogue();
  const starCount = cat.count + PlanetCount;
  const starData = new Float32Array(starCount * 8);
  for (let i = 0; i < cat.count; i++) {
    const o = i * 8;
    starData[o + 0] = cat.dirs[i * 3 + 0];
    starData[o + 1] = cat.dirs[i * 3 + 1];
    starData[o + 2] = cat.dirs[i * 3 + 2];
    starData[o + 3] = 0;
    starData[o + 4] = cat.colors[i * 3 + 0];
    starData[o + 5] = cat.colors[i * 3 + 1];
    starData[o + 6] = cat.colors[i * 3 + 2];
    starData[o + 7] = cat.mags[i];
  }
  // Initialize planet slots to unit sentinel vectors (magnitude 20 = invisible) so no NaN occurs before first celestial frame.
  for (let p = 0; p < PlanetCount; p++) {
    const o = (cat.count + p) * 8;
    starData[o + 2] = 1;
    starData[o + 3] = 1;
    starData[o + 7] = 20;
  }
  const starBuffer = device.createBuffer({ size: starData.byteLength, usage: GPUBufferUsage.VERTEX | GPUBufferUsage.COPY_DST });
  device.queue.writeBuffer(starBuffer, 0, starData);
  const planetSlice = new Float32Array(PlanetCount * 8);

  // Live planetary weather atlas (128x128 RGBA8: top 64 = cloud/precip/pressure/rh, bottom 64 = u/v/T/vort).
  const weatherSampler = device.createSampler({ magFilter: "linear", minFilter: "linear", addressModeU: "repeat", addressModeV: "clamp-to-edge" });
  let weatherTex = device.createTexture({ size: [128, 128], format: "rgba8unorm", usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST });
  const initWeather = new Uint8Array(128 * 128 * 4);
  for (let i = 0; i < 128 * 128; i++) {
    initWeather[i * 4 + 0] = i < 128 * 64 ? 0 : 128;
    initWeather[i * 4 + 1] = i < 128 * 64 ? 0 : 128;
    initWeather[i * 4 + 2] = 151; // 1013 hPa / ~15°C neutral
    initWeather[i * 4 + 3] = 128;
  }
  device.queue.writeTexture({ texture: weatherTex }, initWeather, { bytesPerRow: 128 * 4 }, [128, 128]);
  let weatherWidth = 128;
  let weatherHeight = 128;
  const makeGlobeBind = (tex: GPUTexture) => device.createBindGroup({
    layout: spaceLayout,
    entries: [
      { binding: 0, resource: { buffer: uniformBuffer } },
      { binding: 1, resource: tex.createView() },
      { binding: 2, resource: weatherSampler },
    ],
  });
  let globeBindGroup = makeGlobeBind(weatherTex);

  // Milky Way texture: reuses Three.js's already-uploaded 8K rgba8unorm-srgb GPUTexture on the shared GPUDevice
  // (avoiding a duplicate 128 MiB upload; DREV-023), falling back to a 1x1 black placeholder until ready.
  const mwSampler = device.createSampler({ magFilter: "linear", minFilter: "linear", addressModeU: "repeat", addressModeV: "clamp-to-edge" });
  let mwOwned: GPUTexture | undefined = device.createTexture({
    size: [1, 1],
    format: "rgba8unorm-srgb",
    usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST,
  });
  device.queue.writeTexture({ texture: mwOwned }, new Uint8Array([0, 0, 0, 255]), { bytesPerRow: 4 }, [1, 1]);
  let mwBound: GPUTexture = mwOwned;
  const makeSpaceBind = (tex: GPUTexture) => device.createBindGroup({
    layout: spaceLayout,
    entries: [
      { binding: 0, resource: { buffer: uniformBuffer } },
      { binding: 1, resource: tex.createView() },
      { binding: 2, resource: mwSampler },
    ],
  });
  let spaceBindGroup = makeSpaceBind(mwBound);

  if (!sharedMilkyWay) {
    void getMilkyWayTexture().ready.then((img) => {
      if (!img || disposed || broken) return;
      const nextTex = device.createTexture({
        size: [img.naturalWidth, img.naturalHeight],
        format: "rgba8unorm-srgb",
        usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST | GPUTextureUsage.RENDER_ATTACHMENT,
      });
      device.queue.copyExternalImageToTexture({ source: img, flipY: true }, { texture: nextTex }, [img.naturalWidth, img.naturalHeight]);
      mwOwned?.destroy();
      mwOwned = nextTex;
      mwBound = nextTex;
      spaceBindGroup = makeSpaceBind(mwBound);
    });
  }

  let mesh: { vertices: GPUBuffer; indices: GPUBuffer; indexCount: number; radius: number; seaLevel: number } | undefined;
  let depth: { texture: GPUTexture; view: GPUTextureView; width: number; height: number } | undefined;

  function ensureDepth(width: number, height: number) {
    if (depth && depth.width === width && depth.height === height) return depth.view;
    depth?.texture.destroy();
    const texture = device.createTexture({ size: [width, height], format: "depth24plus", usage: GPUTextureUsage.RENDER_ATTACHMENT });
    depth = { texture, view: texture.createView(), width, height };
    return depth.view;
  }

  return {
    get usable() { return !broken; },
    load(sphere: SphereWorldInfo) {
      if (broken) return;
      mesh?.vertices.destroy();
      mesh?.indices.destroy();
      const { globe, radius, seaLevel } = sphere;
      const count = globe.elevations.length;
      const interleaved = new Float32Array(count * 18);
      const hasNorm = globe.normals && globe.normals.length >= count * 3;
      const hasPair = globe.tectonics && globe.tectonics.length >= count * 2;
      const hasDiag = globe.diagnostics && globe.diagnostics.length >= count * 4;
      const hasOceanMask = globe.ocean && globe.ocean.length >= count;
      for (let i = 0; i < count; i++) {
        const dst = i * 18;
        const elev = globe.elevations[i];
        interleaved[dst + 0] = globe.positions[i * 3 + 0];
        interleaved[dst + 1] = globe.positions[i * 3 + 1];
        interleaved[dst + 2] = globe.positions[i * 3 + 2];
        interleaved[dst + 3] = hasNorm ? globe.normals![i * 3 + 0] : globe.positions[i * 3 + 0];
        interleaved[dst + 4] = hasNorm ? globe.normals![i * 3 + 1] : globe.positions[i * 3 + 1];
        interleaved[dst + 5] = hasNorm ? globe.normals![i * 3 + 2] : globe.positions[i * 3 + 2];
        interleaved[dst + 6] = globe.colors[i * 3 + 0];
        interleaved[dst + 7] = globe.colors[i * 3 + 1];
        interleaved[dst + 8] = globe.colors[i * 3 + 2];
        interleaved[dst + 9] = elev;
        interleaved[dst + 10] = globe.crust ? globe.crust[i] : 0;
        interleaved[dst + 11] = hasPair ? globe.tectonics![i * 2 + 0] : 1;
        interleaved[dst + 12] = hasPair ? globe.tectonics![i * 2 + 1] : 0;
        interleaved[dst + 13] = hasDiag ? globe.diagnostics![i * 4 + 0] : 0;
        interleaved[dst + 14] = hasDiag ? globe.diagnostics![i * 4 + 1] : 0;
        interleaved[dst + 15] = hasDiag ? globe.diagnostics![i * 4 + 2] : 15;
        interleaved[dst + 16] = hasDiag ? globe.diagnostics![i * 4 + 3] : 0.8;
        interleaved[dst + 17] = hasOceanMask ? globe.ocean![i] : (seaLevel > -50000 && elev <= seaLevel + 0.5 ? 1 : 0);
      }
      const vertices = device.createBuffer({ size: interleaved.byteLength, usage: GPUBufferUsage.VERTEX | GPUBufferUsage.COPY_DST });
      device.queue.writeBuffer(vertices, 0, interleaved);
      const indices = device.createBuffer({ size: globe.indices.byteLength, usage: GPUBufferUsage.INDEX | GPUBufferUsage.COPY_DST });
      device.queue.writeBuffer(indices, 0, globe.indices as Uint32Array<ArrayBuffer>);
      mesh = { vertices, indices, indexCount: globe.indices.length, radius, seaLevel };
    },
    updateWeather(gw: GlobalWeatherMap) {
      if (broken || disposed || !gw.data.byteLength) return;
      if (gw.width !== weatherWidth || gw.height !== weatherHeight) {
        weatherTex.destroy();
        weatherTex = device.createTexture({
          size: [gw.width, gw.height],
          format: "rgba8unorm",
          usage: GPUTextureUsage.TEXTURE_BINDING | GPUTextureUsage.COPY_DST,
        });
        weatherWidth = gw.width;
        weatherHeight = gw.height;
        globeBindGroup = makeGlobeBind(weatherTex);
      }
      device.queue.writeTexture(
        { texture: weatherTex },
        gw.data as Uint8Array<ArrayBuffer>,
        { bytesPerRow: gw.width * 4 },
        [gw.width, gw.height],
      );
    },
    draw(
      view: GlobeView,
      [width, height]: Extent,
      sunEcef: Point,
      celestial?: CelestialFrame,
      inspector: GlobeInspectorState = { lens: 0, showPlates: false, showGrid: true, flatLit: false },
    ) {
      if (broken || !mesh) return;
      const pixelW = Math.max(1, Math.round(width * devicePixelRatio));
      const pixelH = Math.max(1, Math.round(height * devicePixelRatio));
      if (canvas.width !== pixelW) canvas.width = pixelW;
      if (canvas.height !== pixelH) canvas.height = pixelH;

      const aspect = width / Math.max(1, height);
      const basis = writeViewProjection(view, aspect, uniforms, 0);
      uniforms[16] = basis.eye[0];
      uniforms[17] = basis.eye[1];
      uniforms[18] = basis.eye[2];
      uniforms[19] = aspect;
      uniforms[20] = sunEcef[0];
      uniforms[21] = sunEcef[1];
      uniforms[22] = sunEcef[2];
      uniforms[23] = mesh.seaLevel;
      uniforms[24] = basis.right[0];
      uniforms[25] = basis.right[1];
      uniforms[26] = basis.right[2];
      uniforms[27] = TanHalfFov;
      uniforms[28] = basis.up[0];
      uniforms[29] = basis.up[1];
      uniforms[30] = basis.up[2];
      uniforms[31] = mesh.seaLevel <= -50000 ? 1 : 0;
      uniforms[32] = basis.forward[0];
      uniforms[33] = basis.forward[1];
      uniforms[34] = basis.forward[2];
      uniforms[35] = mesh.radius;

      const jx = celestial?.j2000EcefX ?? [1, 0, 0];
      const jy = celestial?.j2000EcefY ?? [0, 1, 0];
      const jz = celestial?.j2000EcefZ ?? [0, 0, 1];
      uniforms[36] = jx[0]; uniforms[37] = jx[1]; uniforms[38] = jx[2]; uniforms[39] = pixelW;
      uniforms[40] = jy[0]; uniforms[41] = jy[1]; uniforms[42] = jy[2]; uniforms[43] = pixelH;
      uniforms[44] = jz[0]; uniforms[45] = jz[1]; uniforms[46] = jz[2]; uniforms[47] = inspector.showPlates ? 1 : 0;
      const au = celestial?.aurora;
      const dip = au?.dipoleNorthEcef ?? [0, 0, 1];
      uniforms[48] = dip[0]; uniforms[49] = dip[1]; uniforms[50] = dip[2]; uniforms[51] = au?.ovalLatRad ?? 1.18;
      uniforms[52] = au?.ovalWidthRad ?? 0.07;
      uniforms[53] = au?.intensity ?? 0;
      uniforms[54] = au?.oxygenShare ?? 1;
      uniforms[55] = performance.now() / 1000;
      uniforms[56] = inspector.lens;
      uniforms[57] = inspector.showGrid ? 1 : 0;
      uniforms[58] = inspector.flatLit ? 1 : 0;
      uniforms[59] = 0;
      device.queue.writeBuffer(uniformBuffer, 0, uniforms);

      if (celestial?.planets) {
        const n = Math.min(PlanetCount, celestial.planets.length);
        for (let i = 0; i < n; i++) {
          const p = celestial.planets[i];
          const [r, g, b] = bvToLinearRgb(p.bv);
          planetSlice.set([p.ecefDir[0], p.ecefDir[1], p.ecefDir[2], 1, r, g, b, p.magnitude], i * 8);
        }
        device.queue.writeBuffer(starBuffer, cat.count * 8 * 4, planetSlice);
      }

      const sharedMw = sharedMilkyWay?.();
      if (sharedMw && sharedMw !== mwBound && sharedMw.width > 1) {
        mwBound = sharedMw;
        spaceBindGroup = makeSpaceBind(mwBound);
        mwOwned?.destroy();
        mwOwned = undefined;
      }

      const encoder = device.createCommandEncoder({ label: "globe-map" });
      const pass = encoder.beginRenderPass({
        colorAttachments: [{ view: context.getCurrentTexture().createView(), loadOp: "clear", storeOp: "store", clearValue: [0.005, 0.008, 0.014, 1] }],
        depthStencilAttachment: { view: ensureDepth(pixelW, pixelH), depthClearValue: 1, depthLoadOp: "clear", depthStoreOp: "store" },
      });
      pass.setBindGroup(0, spaceBindGroup);
      pass.setPipeline(spacePipeline);
      pass.draw(3);
      pass.setBindGroup(0, uniformBindGroup);
      pass.setPipeline(starPipeline);
      pass.setVertexBuffer(0, starBuffer);
      pass.draw(6, starCount);
      pass.setBindGroup(0, globeBindGroup);
      pass.setPipeline(globePipeline);
      pass.setVertexBuffer(0, mesh.vertices);
      pass.setIndexBuffer(mesh.indices, "uint32");
      pass.drawIndexed(mesh.indexCount);
      pass.end();
      device.queue.submit([encoder.finish()]);
    },
    dispose() {
      broken = disposed = true;
      mesh?.vertices.destroy();
      mesh?.indices.destroy();
      mesh = undefined;
      depth?.texture.destroy();
      depth = undefined;
      starBuffer.destroy();
      mwOwned?.destroy();
      mwOwned = undefined;
      weatherTex.destroy();
      uniformBuffer.destroy();
      context.unconfigure();
    },
  };
}

export type GlobeSurface = ReturnType<typeof createGlobeSurface>;
