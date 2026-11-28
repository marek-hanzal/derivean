/// <reference types="@webgpu/types" />
import type { Point, SphereWorldInfo } from "../../../contract/GameBridge";
import { GlobeFovY, writeViewProjection } from "../fn/globeMath";
import { GlobeMeshWgsl, GlobeUniformBytes, SpaceBackdropWgsl } from "../fn/globeShader";
import type { Extent, GlobeView } from "../type/GlobeView";

const TanHalfFov = Math.tan(GlobeFovY * 0.5);

// WebGPU renderer for the interactive 3D planet globe map on its own canvas using the scene's GPUDevice.
export function createGlobeSurface(canvas: HTMLCanvasElement, device: GPUDevice, failed: (error: unknown) => void) {
  const context = canvas.getContext("webgpu");
  if (!context) throw new Error("The globe map needs a WebGPU canvas");
  const format = navigator.gpu.getPreferredCanvasFormat();
  context.configure({ device, format, alphaMode: "opaque" });

  let broken = false;
  let disposed = false;
  device.pushErrorScope("validation");

  const bindLayout = device.createBindGroupLayout({
    entries: [{ binding: 0, visibility: GPUShaderStage.VERTEX | GPUShaderStage.FRAGMENT, buffer: { type: "uniform" } }],
  });
  const pipelineLayout = device.createPipelineLayout({ bindGroupLayouts: [bindLayout] });

  const spaceModule = device.createShaderModule({ label: "globe-space", code: SpaceBackdropWgsl });
  const spacePipeline = device.createRenderPipeline({
    label: "globe-space",
    layout: pipelineLayout,
    vertex: { module: spaceModule, entryPoint: "corner" },
    fragment: { module: spaceModule, entryPoint: "backdrop", targets: [{ format }] },
    depthStencil: { format: "depth24plus", depthWriteEnabled: false, depthCompare: "always" },
  });

  const globeModule = device.createShaderModule({ label: "globe-mesh", code: GlobeMeshWgsl });
  const globePipeline = device.createRenderPipeline({
    label: "globe-mesh",
    layout: pipelineLayout,
    vertex: {
      module: globeModule,
      entryPoint: "project",
      buffers: [{
        arrayStride: 8 * 4,
        attributes: [
          { shaderLocation: 0, offset: 0, format: "float32x3" },
          { shaderLocation: 1, offset: 12, format: "float32x3" },
          { shaderLocation: 2, offset: 24, format: "float32" },
          { shaderLocation: 3, offset: 28, format: "float32" },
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
  const bindGroup = device.createBindGroup({
    layout: bindLayout,
    entries: [{ binding: 0, resource: { buffer: uniformBuffer } }],
  });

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
      const interleaved = new Float32Array(count * 8);
      for (let i = 0; i < count; i++) {
        const dst = i * 8;
        const elev = globe.elevations[i];
        interleaved[dst + 0] = globe.positions[i * 3 + 0];
        interleaved[dst + 1] = globe.positions[i * 3 + 1];
        interleaved[dst + 2] = globe.positions[i * 3 + 2];
        interleaved[dst + 3] = globe.colors[i * 3 + 0];
        interleaved[dst + 4] = globe.colors[i * 3 + 1];
        interleaved[dst + 5] = globe.colors[i * 3 + 2];
        interleaved[dst + 6] = elev;
        // True underlying continental felsic crust thickness (m) for submerged continent/shelf overlay.
        interleaved[dst + 7] = globe.crust ? globe.crust[i] : 0;
      }
      const vertices = device.createBuffer({ size: interleaved.byteLength, usage: GPUBufferUsage.VERTEX | GPUBufferUsage.COPY_DST });
      device.queue.writeBuffer(vertices, 0, interleaved);
      const indices = device.createBuffer({ size: globe.indices.byteLength, usage: GPUBufferUsage.INDEX | GPUBufferUsage.COPY_DST });
      device.queue.writeBuffer(indices, 0, globe.indices as Uint32Array<ArrayBuffer>);
      mesh = { vertices, indices, indexCount: globe.indices.length, radius, seaLevel };
    },
    draw(view: GlobeView, [width, height]: Extent, sunEcef: Point) {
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
      device.queue.writeBuffer(uniformBuffer, 0, uniforms);

      const encoder = device.createCommandEncoder({ label: "globe-map" });
      const pass = encoder.beginRenderPass({
        colorAttachments: [{ view: context.getCurrentTexture().createView(), loadOp: "clear", storeOp: "store", clearValue: [0.015, 0.022, 0.036, 1] }],
        depthStencilAttachment: { view: ensureDepth(pixelW, pixelH), depthClearValue: 1, depthLoadOp: "clear", depthStoreOp: "store" },
      });
      pass.setBindGroup(0, bindGroup);
      pass.setPipeline(spacePipeline);
      pass.draw(3);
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
      uniformBuffer.destroy();
      context.unconfigure();
    },
  };
}

export type GlobeSurface = ReturnType<typeof createGlobeSurface>;
