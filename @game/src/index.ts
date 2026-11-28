import "./shell/ui/shell.css";
import "./launcher/ui/launcher.css";
import "./hud/ui/hud.css";
import "./inspector/ui/inspector.css";
import "./capture/ui/capture.css";
import "./calendar/ui/clock.css";
import "./map/ui/map.css";

import type { Frame, WorldInfo, WorldOptions } from "../contract/GameBridge";
import { createClockPanel } from "./calendar/service/ClockPanel";
import { createWorldClock } from "./calendar/service/WorldClock";
import { dataLevels } from "./capture/fn/dataLevels";
import { hazeRecord } from "./capture/fn/hazeRecord";
import { createCaptureDriver } from "./capture/service/CaptureDriver";
import { createWorldControls } from "./control/service/WorldControls";
import { createFrameMetrics } from "./diagnostics/service/FrameMetrics";
import { select } from "./dom/fn/select";
import { worldName } from "./hud/fn/worldName";
import { createGameHud } from "./hud/service/GameHud";
import { createInspector } from "./inspector/service/Inspector";
import { streamingProgress } from "./launcher/fn/streamingProgress";
import { createWorldLauncher } from "./launcher/service/WorldLauncher";
import { createWorldMap } from "./map/service/WorldMap";
import { createCubeScene } from "./scene/service/CubeScene";
import { cubeWorlds } from "./session/fn/cubeWorlds";
import { createWorldSession } from "./session/service/WorldSession";
import { formatAge } from "./units/fn/age";
import { metres } from "./units/fn/length";

type UiMode = "boot" | "menu" | "map" | "play" | "capture";

const game = select(document, "#game");
const canvas = select<HTMLCanvasElement>(document, "#world");
const menu = select(document, "#menu");
const hudRoot = select(document, "#hud");
const play = select<HTMLButtonElement>(document, "#play");
const playLabel = select(document, "#play-label");
const message = select(document, "#message");
const output = select<HTMLOutputElement>(document, "#metrics");
const captureLine = select(document, "#capture-line");

let start: ((options?: WorldOptions) => void) | undefined;
let enterable = false;
let broken = false;
let inspectRequested = false;
let generating: { options: WorldOptions | undefined; since: number } | undefined;

const launcher = createWorldLauncher(menu, (options) => start?.(options));

function showError(error: unknown) {
  enterable = false;
  broken = true;
  generating = undefined;
  playLabel.textContent = start ? "Try again" : "World unavailable";
  play.disabled = !start;
  message.textContent = (error instanceof Error ? error.message : String(error)) || "The world failed without saying why";
  message.hidden = false;
  launcher.progress("");
  launcher.forget();
  if (document.pointerLockElement) document.exitPointerLock();
  menu.hidden = false;
  hudRoot.hidden = true;
  if (game.dataset.mode !== "capture") game.dataset.mode = "menu";
  void window.deriveanCapture?.finish(message.textContent);
}

// Single-owner UI mode state machine (`boot` | `menu` | `map` | `play` | `capture`):
// Eliminates all pointer-lock races, multi-Escape loops, and map/menu conflicts.
function compose() {
  const scene = createCubeScene(canvas, showError);
  const metrics = createFrameMetrics(output);
  const hud = createGameHud(hudRoot);
  const inspector = createInspector(select(document, "#inspector"), window.derivean);

  let uiMode: UiMode = "boot";
  let lastWorld: WorldInfo | undefined;
  let lastFrame: Frame | undefined;
  let unlockedAt = -Infinity;
  let lockTimer: number | undefined;
  let escResumeArmed = false;

  function clearLockRetry() {
    if (lockTimer !== undefined) {
      window.clearTimeout(lockTimer);
      lockTimer = undefined;
    }
  }

  function applyMode(next: UiMode, span?: number) {
    if (uiMode === "capture" && next !== "capture") return;
    clearLockRetry();
    escResumeArmed = false;
    uiMode = next;
    game.dataset.mode = next === "map" ? "play" : next;

    if (next === "boot") {
      menu.hidden = false;
      hudRoot.hidden = true;
      map.setMode("closed");
      return;
    }
    if (next === "menu") {
      menu.hidden = false;
      hudRoot.hidden = true;
      if (enterable && !broken) {
        playLabel.textContent = session.visited ? "Resume world" : "Enter world";
        map.setMode("menu", undefined, lastWorld, lastFrame);
      } else {
        map.setMode("closed");
      }
      if (document.pointerLockElement) document.exitPointerLock();
      return;
    }
    if (next === "map") {
      if (!enterable || broken) return applyMode("menu");
      menu.hidden = true;
      hudRoot.hidden = true;
      if (!map.setMode("map", span, lastWorld, lastFrame)) return applyMode("play");
      if (document.pointerLockElement) document.exitPointerLock();
      return;
    }
    if (next === "play") {
      if (!enterable || broken) return applyMode("menu");
      message.hidden = true;
      menu.hidden = true;
      hudRoot.hidden = false;
      map.setMode("closed");
      requestLockWithRetry();
    }
  }

  // Requests pointer lock cleanly; if Chromium's post-Escape ~1.25 s cooldown rejects a fast re-lock,
  // retries once as soon as the cooldown window clears instead of bouncing the player back to the menu.
  function requestLockWithRetry() {
    clearLockRetry();
    if (uiMode !== "play" || controls.locked()) return;
    void Promise.resolve().then(() => controls.lock()).catch(() => {
      if (uiMode !== "play" || controls.locked()) return;
      const elapsed = performance.now() - unlockedAt;
      if (elapsed < 1350) {
        lockTimer = window.setTimeout(() => {
          lockTimer = undefined;
          if (uiMode !== "play" || controls.locked()) return;
          void Promise.resolve().then(() => controls.lock()).catch(() => {});
        }, Math.max(40, 1320 - elapsed));
      }
    });
  }

  const controls = createWorldControls(canvas, (locked) => {
    if (uiMode === "capture") return;
    if (locked) {
      clearLockRetry();
      if (uiMode !== "play") applyMode("play");
      return;
    }
    unlockedAt = performance.now();
    // Exiting pointer lock while in play opens the clean menu cleanly in 1 press.
    // Exiting pointer lock intentionally for the M map leaves uiMode === "map" untouched!
    if (uiMode === "play") applyMode("menu");
  });

  // Clicking the 3D world canvas while already in play mode (e.g. if pointer lock waited on cooldown) locks immediately.
  canvas.addEventListener("pointerdown", () => {
    if (uiMode === "play" && !controls.locked()) requestLockWithRetry();
  });

  const clock = createWorldClock();
  const map = createWorldMap(select(document, "#map"), {
    clock,
    canEnter: () => enterable && !broken,
    device: () => scene.device,
    milkyWayTexture: () => scene.milkyWayTexture?.(),
    onTeleport: () => applyMode("play"),
    onFailure: () => {
      if (uiMode === "map") applyMode("play");
    },
  });

  const clockPanel = createClockPanel(menu, hudRoot, clock);
  const session = createWorldSession(cubeWorlds(window.derivean), scene, metrics, clock, {
    starting(options) {
      enterable = false;
      broken = false;
      generating = { options, since: performance.now() };
      play.disabled = true;
      playLabel.textContent = "Preparing world";
      message.hidden = true;
      inspector.close();
      clockPanel.reset();
      applyMode("boot");
    },
    started(world) {
      generating = undefined;
      lastWorld = world;
      controls.configure(world);
      hud.world(world);
    },
    frame(frame, world) {
      lastWorld = world;
      lastFrame = frame;
      launcher.progress(streamingProgress(frame));
      if (!enterable && frame.streamingReady) {
        enterable = true;
        play.disabled = false;
        playLabel.textContent = "Enter world";
        if (uiMode === "boot") applyMode("menu");
      }
      // Show base globe preview as soon as the planet sphere exists in menu mode.
      if (uiMode === "menu" && enterable && !broken && !map.open && world.sphere) {
        map.setMode("menu", undefined, world, frame);
      }
    },
    failed(error) {
      map.setMode("closed");
      showError(error);
    },
  });
  start = session.start;

  play.addEventListener("click", () => {
    message.hidden = true;
    if (broken) return launcher.open();
    applyMode("play");
  });

  // Single authoritative keyboard router for Escape, M, and in-game shortcuts.
  window.addEventListener("keydown", (event) => {
    if (event.repeat || uiMode === "capture") return;
    const tag = document.activeElement?.tagName;
    if (tag === "INPUT" || tag === "TEXTAREA") {
      if (event.code === "Escape") (document.activeElement as HTMLElement).blur();
      return;
    }
    if (event.code === "Escape") {
      if (uiMode === "play" && !controls.locked()) {
        event.preventDefault();
        applyMode("menu");
        return;
      }
      // Wait for Escape keyup before locking pointer so Chromium doesn't immediately unlock on the same keydown.
      if ((uiMode === "menu" || uiMode === "map") && enterable && !broken) {
        if (performance.now() - unlockedAt < 180) return;
        event.preventDefault();
        escResumeArmed = true;
      }
      return;
    }
    if (event.code === "KeyM") {
      if (uiMode === "play" && enterable && !broken) {
        event.preventDefault();
        applyMode("map");
      } else if (uiMode === "map") {
        event.preventDefault();
        applyMode("play");
      }
      return;
    }
    if (uiMode !== "play" || !controls.locked()) return;
    if (event.code === "F3") {
      event.preventDefault();
      output.hidden = !output.hidden;
    }
    if (event.code === "KeyL") scene.plain = !scene.plain;
    if (event.code === "KeyI") inspectRequested = true;
    clockPanel.press(event.code);
  });

  window.addEventListener("keyup", (event) => {
    if (!escResumeArmed || event.code !== "Escape") return;
    escResumeArmed = false;
    if ((uiMode === "menu" || uiMode === "map") && enterable && !broken) {
      applyMode("play");
    }
  });

  window.addEventListener("blur", () => {
    escResumeArmed = false;
    clearLockRetry();
  });

  function draw(time: number) {
    requestAnimationFrame(draw);
    if (generating) {
      const { options, since } = generating;
      const which = options ? ` · seed ${options.seed} · ${formatAge(options.age)}` : "";
      launcher.progress(`Generating the planet${which} · ${Math.max(0, Math.floor((time - since) / 1000))} s`);
    }
    scene.covered = map.open;
    const shown = session.tick(time);
    if (!shown) return;
    const { world, frame, active, pilot } = shown;
    clockPanel.paint(frame);
    map.paint(world, frame, pilot.yaw, time);
    if (!captureLine.hidden) {
      const [x, y, z] = frame.eye;
      captureLine.textContent = `${worldName(world)}   X ${metres(x)}  Y ${metres(y)}  Z ${metres(z)} m`;
    }
    if (!active) return;
    if (inspectRequested) {
      inspectRequested = false;
      if (inspector.open) inspector.close();
      else {
        const at = frame.target?.voxel.map((cell) => (cell + 0.5) * world.voxelSize) ?? frame.eye;
        void inspector.inspect(at[0], at[2]);
      }
    }
    hud.paint(world, frame, pilot);
    if (metrics.open) {
      metrics.paint(time, frame, {
        calls: scene.renderStats.calls, triangles: scene.renderStats.triangles, levels: scene.levelCounts(),
        yaw: pilot.yaw, pitch: pilot.pitch, rate: clock.rate, cloudMs: scene.cloudCost(),
        backend: scene.backend, draw: scene.timings(),
      });
    }
  }
  requestAnimationFrame(draw);
  return { scene, metrics, session, controls, clock, map, setCapture: () => { uiMode = "capture"; game.dataset.mode = "capture"; } };
}

async function boot() {
  const { scene, metrics, session, controls, clock, map, setCapture } = compose();
  const capture = window.deriveanCapture;
  if (!capture) {
    session.steer(map.steer(controls.pilot));
    launcher.open();
    return;
  }
  const plan = await capture.plan();
  setCapture();
  captureLine.hidden = false;
  session.steer(createCaptureDriver(capture, plan, {
    clock,
    setPlain(plain) { scene.plain = plain; },
    setClouds: scene.veil,
    findWeather: scene.findWeather,
    startLap: metrics.startLap,
    setMap: (span) => span === undefined ? map.setMode("closed") : void map.setMode("map", span),
    mapSettled: map.settled,
    measure: (lap) => ({
      frameMs: lap ? metrics.endLap() : metrics.frames(), roundTripMs: metrics.roundTrips(),
      drawCalls: scene.renderStats.calls, triangles: scene.renderStats.triangles, chunksByLevel: scene.levelCounts(),
      metresPerSecond: Number(metrics.speed.toFixed(1)), viewport: [canvas.clientWidth, canvas.clientHeight],
      cloudGpuMs: scene.cloudCost(), map: map.describe(), backend: scene.backend,
      drawMs: scene.timings(), haze: hazeRecord(scene.air()),
    }),
    survey: (x, z) => dataLevels(window.derivean, x, z),
    bench: (frames, batches) => scene.bench(frames, batches),
  }));
  session.start(plan.world);
}

select(document, "#quit").addEventListener("click", () => { void window.derivean.quit(); });
void boot().catch(showError);
