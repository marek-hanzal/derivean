import { AgXToneMapping, PerspectiveCamera, Scene, type Texture, WebGPURenderer } from "three/webgpu";
import type { BrushShape, Frame, Point, WorldInfo } from "../../../contract/GameBridge";
import type { WeatherSought } from "../../clouds/fn/findWeather";
import { Exposure } from "../../sky/constant/air";
import { getMilkyWayTexture } from "../../sky/fn/skyAssets";
import type { WorldView } from "../type/WorldView";
import { createCubeStage } from "./CubeStage";

// The world on screen: the WebGPU renderer and its camera, which outlive worlds; `load` swaps the stage. Depth
// is reversed in a float buffer, because one view holds cubes 6 cm from the eye and mountains hundreds of
// kilometres away. The scene is drawn single-sampled into the cloud pass's HDR target and smoothed by Karis-weighted
// perceptual FXAA in the compose pass, so the canvas itself needs no antialiasing. The game draws with WebGPU alone: three.js would fall back to WebGL 2 where WebGPU cannot be had,
// and that is switched off (three 0.187 offers no option for it, so its `_getFallback` is cleared), and a renderer
// that still came up on anything else is refused. Nothing is drawn until the device is there; one that cannot be
// had is reported through `failed`.
export function createCubeScene(canvas: HTMLCanvasElement, failed: (error: unknown) => void): WorldView {
  const renderer = new WebGPURenderer({
    canvas, antialias: false, powerPreference: "high-performance", reversedDepthBuffer: true, trackTimestamp: true,
  });
  (renderer as unknown as { _getFallback: null })._getFallback = null;
  renderer.setPixelRatio(Math.min(devicePixelRatio, 1.5));
  renderer.toneMapping = AgXToneMapping;
  renderer.toneMappingExposure = Exposure;

  const scene = new Scene();
  scene.matrixAutoUpdate = false;
  const BaseFov = 62;
  const TeleFov = 16;
  const camera = new PerspectiveCamera(BaseFov, 1, 0.055, 1000);
  camera.rotation.order = "YXZ";
  // Holding Z engages a smooth optical telephoto zoom (62° -> 16° FOV, ~3.9x magnification) for viewing lunar
  // craters, comets, planets, and distant sunset silhouettes behind mountain ridges without faking angular size.
  // Pressing F cycles the handheld flashlight: Off -> Pocket LED -> Mega Searchlight -> Overdrive Flood.
  let zooming = false;
  let flashlight = 0;
  window.addEventListener("keydown", (event) => {
    if (document.pointerLockElement !== canvas) return;
    if (event.code === "KeyZ") zooming = true;
    else if (event.code === "KeyF" && !event.repeat) {
      flashlight = (flashlight + 1) % 4;
      stage?.setFlashlight(flashlight);
    }
  });
  window.addEventListener("keyup", (event) => {
    if (event.code === "KeyZ") zooming = false;
  });
  window.addEventListener("blur", () => { zooming = false; });
  document.addEventListener("pointerlockchange", () => {
    if (document.pointerLockElement !== canvas) zooming = false;
  });
  const renderStats = { calls: 0, triangles: 0 };
  let stage: ReturnType<typeof createCubeStage> | undefined;
  let backend = "starting";
  let cpuMs = 0;
  let gpuMs: number | null = null;
  let drawn = 0;
  let plain = false;
  let covered = false;
  let width = 0;
  let height = 0;
  // The canvas's size in CSS pixels as layout last gave it, kept by an observer so that a frame does not ask layout
  // for it. A canvas with no area (a collapsed window) is not drawn: a camera of aspect 0 projects to NaN, and the
  // device refuses targets of size 0.
  let layout = { width: canvas.clientWidth, height: canvas.clientHeight };
  new ResizeObserver(() => { layout = { width: canvas.clientWidth, height: canvas.clientHeight }; }).observe(canvas);
  // While a bench runs it alone draws, so the frames it times are not shared with the display's.
  let benching = false;

  void renderer.init().then(() => {
    if (!(renderer.backend as { isWebGPUBackend?: boolean }).isWebGPUBackend) throw new Error("not a WebGPU device");
    backend = "WebGPU";
  }).catch((error: unknown) => failed(new Error(`WebGPU is required: ${error instanceof Error ? error.message : String(error)}`)));

  return {
    get backend() { return backend; },
    get device() { return backend === "WebGPU" ? (renderer.backend as unknown as { device: GPUDevice }).device : undefined; },
    milkyWayTexture() {
      if (backend !== "WebGPU") return undefined;
      const mw = getMilkyWayTexture().texture;
      const getGpu = () => (renderer.backend as unknown as { get?: (t: Texture) => { texture?: GPUTexture } }).get?.(mw)?.texture;
      let tex = getGpu();
      const img = mw.image as { naturalWidth?: number } | undefined;
      if ((!tex || tex.width <= 1) && img && (img.naturalWidth ?? 0) > 1) {
        // Upload the shared 8K Milky Way on demand even while the 3D scene is covered by the startup Menu globe (DREV-023).
        renderer.initTexture(mw);
        tex = getGpu();
      }
      return tex && tex.width > 1 ? tex : undefined;
    },
    load(world: WorldInfo) {
      stage?.dispose();
      stage = createCubeStage(scene, camera, world);
      stage.shade(plain);
      stage.setFlashlight(flashlight);
    },
    // Leaves the canvas blank: the launcher is what shows until the next world loads.
    unload() {
      stage?.dispose();
      stage = undefined;
      if (backend !== "starting") renderer.clear();
    },
    get covered() { return covered; },
    set covered(value: boolean) { covered = value; },
    // The choice outlives the world it was made in.
    get plain() { return plain; },
    set plain(value: boolean) {
      plain = value;
      stage?.shade(value);
    },
    apply(frame: Frame) { stage?.apply(frame); },
    target(point: Point | undefined, shape: BrushShape, radius: number) { stage?.target(point, shape, radius); },
    draw(entered: boolean, yaw: number, pitch: number, dt: number, time: number) {
      if (!stage || covered || benching || backend === "starting" || layout.width < 1 || layout.height < 1) return;
      if (layout.width !== width || layout.height !== height) {
        ({ width, height } = layout);
        renderer.setSize(width, height, false);
        camera.aspect = width / height;
        camera.updateProjectionMatrix();
      }
      const targetFov = zooming ? TeleFov : BaseFov;
      if (Math.abs(camera.fov - targetFov) > 0.02) {
        camera.fov += (targetFov - camera.fov) * (1 - Math.exp(-10 * dt));
        camera.updateProjectionMatrix();
      }
      stage.pose(entered, yaw, pitch, dt, time);
      // Snap exposure cleanly across large calendar skips (+1 day / +1 season); otherwise adapt asymmetrically.
      if (stage.consumeExposureCut()) {
        renderer.toneMappingExposure = stage.exposure;
      } else {
        const adaptRate = stage.exposure < renderer.toneMappingExposure ? 4.8 : 1.25;
        renderer.toneMappingExposure += (stage.exposure - renderer.toneMappingExposure) * (1 - Math.exp(-adaptRate * dt));
      }
      const began = performance.now();
      stage.draw(renderer, () => {
        renderStats.calls = renderer.info.render.drawCalls;
        renderStats.triangles = renderer.info.render.triangles;
      });
      cpuMs += (performance.now() - began - cpuMs) * 0.1;
      // The GPU answers a few frames late, and not at all where it cannot time itself.
      if (++drawn % 8 === 0) {
        void renderer.resolveTimestampsAsync("render").then((taken) => {
          if (typeof taken === "number" && taken > 0) gpuMs = gpuMs === null ? taken : gpuMs + (taken - gpuMs) * 0.2;
        });
      }
    },
    veil(shown: boolean) { stage?.veil(shown); },
    findWeather: (sought: WeatherSought) => stage?.findWeather(sought),
    levelCounts: () => stage?.counts() ?? [],
    air: () => stage?.air ?? null,
    cloudCost: () => null,
    // Time of a frame, as frames drawn back to back in batches of `frames` with the clouds shown and hidden in turn
    // until the GPU is done: the display's vsync cannot hold them back, so the difference is what the clouds cost.
    // Median milliseconds a frame over the batches; null where the device cannot be waited on. Showing the clouds
    // again draws both cloud shadow maps at once, so each batch begins with one frame left out of its time. The
    // light does not ease while the bench draws; the clouds' picture is built up again afterwards.
    async bench(frames: number, batches = 6) {
      const device = (renderer.backend as { device?: { queue: { onSubmittedWorkDone(): Promise<void> } } }).device;
      const benched = stage;
      // Not before a frame has sized the targets, nor on a canvas with no area.
      if (!benched || !device || benching || width < 1 || layout.width < 1 || layout.height < 1) return null;
      // Per batch: milliseconds a frame until the GPU is done, and of those, the page's own to submit the frames.
      const timed = { cloudy: [] as number[], clear: [] as number[], cloudySubmit: [] as number[], clearSubmit: [] as number[] };
      const shown = benched.cloudsShown;
      benching = true;
      benched.hold();
      try {
        for (let batch = 0; batch < batches * 2; batch++) {
          const cloudy = batch % 2 === 0;
          benched.veil(cloudy);
          benched.draw(renderer, () => {});
          await device.queue.onSubmittedWorkDone();
          const began = performance.now();
          for (let frame = 0; frame < frames; frame++) benched.draw(renderer, () => {});
          timed[cloudy ? "cloudySubmit" : "clearSubmit"].push((performance.now() - began) / frames);
          await device.queue.onSubmittedWorkDone();
          timed[cloudy ? "cloudy" : "clear"].push((performance.now() - began) / frames);
        }
        benched.veil(true);
        benched.draw(renderer, () => {});
        await device.queue.onSubmittedWorkDone();
        const passes = await benched.benchPasses(renderer, device, frames);
        const median = (values: number[]) => Number([...values].sort((a, b) => a - b)[values.length >> 1].toFixed(3));
        const cloudy = median(timed.cloudy);
        const clear = median(timed.clear);
        return {
          frames, batches, cloudyMs: cloudy, clearMs: clear, cloudMs: Number((cloudy - clear).toFixed(3)),
          cloudySubmitMs: median(timed.cloudySubmit), clearSubmitMs: median(timed.clearSubmit), passes, ...timed,
        };
      } finally {
        benched.veil(shown);
        benching = false;
      }
    },
    timings: () => ({ cpuMs, gpuMs }),
    renderStats,
  };
}
