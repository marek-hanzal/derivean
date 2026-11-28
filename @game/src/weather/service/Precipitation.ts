import { type Camera, InstancedBufferAttribute, InstancedBufferGeometry, Mesh, PlaneGeometry, type Scene, type Vector3 } from "three/webgpu";
import type { Frame } from "../../../contract/GameBridge";
import type { SkyNodes } from "../../sky/type/SkyNodes";
import { DustStorm, Rain, RainSplash, Shelter, Snow, type Fall } from "../constant/fall";
import { fallMaterial } from "../fn/fallMaterial";

const fract = (value: number) => value - Math.floor(value);

// Multi-layer procedural precipitation & wind-borne weather particles around the eye:
// - Backlit Gaussian rain streaks (scaling smoothly into violent hurricane downpour sheets)
// - Ground-level rain splash & wind-spray mist blanket
// - Soft drifting snowflakes
// - Swirling Saharan amber dust/sandstorm motes during high-wind desert haboobs
export function createPrecipitation(scene: Scene, camera: Camera, sky: SkyNodes) {
  const quad = new PlaneGeometry(1, 1).translate(0, 0.5, 0);

  function falling(fall: Fall) {
    const geometry = new InstancedBufferGeometry();
    geometry.index = quad.index;
    geometry.setAttribute("position", quad.getAttribute("position"));
    geometry.setAttribute("uv", quad.getAttribute("uv"));
    geometry.setAttribute("seed", new InstancedBufferAttribute(Float32Array.from({ length: fall.drops * 3 }, () => Math.random()), 3));
    const look = fallMaterial(fall, sky);
    const mesh = new Mesh(geometry, look.material);
    mesh.frustumCulled = false;
    mesh.renderOrder = 2;
    mesh.visible = false;
    scene.add(mesh);
    return { fall, mesh, geometry, look, travelled: [0, 0, 0] };
  }

  const layers = [falling(Rain), falling(RainSplash), falling(Snow), falling(DustStorm)];
  let rainRate = 0;
  let snowRate = 0;
  let dustRate = 0;
  let hurricaneWind = 0;
  let wind: [number, number] = [0, 0];
  let groundY: number | null = null;
  let sheltered = false;
  let last: number | undefined;

  return {
    apply(frame: Frame) {
      rainRate = frame.weather.rain;
      snowRate = frame.weather.snow;
      wind = frame.weather.wind;
      dustRate = frame.storm?.dustStorm ?? 0;
      hurricaneWind = frame.storm?.hurricaneWind ?? 0;
      groundY = frame.ground;
      sheltered = frame.ground !== null && frame.eye[1] < frame.ground - Shelter;
    },
    update(eye: Vector3, seconds: number, shown: boolean, lightningFlash = 0) {
      const dt = last === undefined ? 0 : Math.min(0.1, Math.max(0, seconds - last));
      last = seconds;
      const wetWind = rainRate > 0.4 ? hurricaneWind * 0.85 : 0;
      const splashRate = Math.min(1, Math.max(0, (rainRate - 1.8) / 14) + wetWind);
      const rates = [rainRate, splashRate, snowRate, dustRate];
      const floorRelY = groundY !== null ? (groundY - eye.y) : -100;
      const nearGroundSplash = groundY !== null && Math.abs(floorRelY) < 28;

      for (let i = 0; i < layers.length; i++) {
        const { fall, mesh, geometry, look, travelled } = layers[i];
        const raw = rates[i];
        const norm = Math.min(1, Math.sqrt(Math.max(0, raw) / fall.heaviest));
        const active = shown && !sheltered && (fall !== RainSplash || nearGroundSplash);
        const count = active && norm > 0.02 ? Math.round(fall.drops * norm) : 0;
        mesh.visible = count > 0;
        if (count === 0) continue;
        geometry.instanceCount = count;
        mesh.position.copy(camera.position);
        mesh.updateMatrix();

        // Hurricane gusts amplify horizontal rain/dust whip realistically.
        const windMul = fall === DustStorm ? 1.15 : (fall === Rain ? (1 + hurricaneWind * 0.45) : 0.75);
        const vy = -fall.speed * (fall === Rain ? (1 + hurricaneWind * 0.35) : 1);
        const velocity = look.velocity.value.set(wind[0] * windMul, vy, wind[1] * windMul);
        travelled[0] = fract(travelled[0] + (velocity.x * dt) / fall.box);
        travelled[1] = fract(travelled[1] + (velocity.y * dt) / fall.box);
        travelled[2] = fract(travelled[2] + (velocity.z * dt) / fall.box);
        look.fallen.value.set(travelled[0], travelled[1], travelled[2]);
        look.eyeInBox.value.set(fract(eye.x / fall.box), fract(eye.y / fall.box), fract(eye.z / fall.box));
        look.seconds.value = seconds;
        look.intensity.value = norm;
        look.flashBoost.value = lightningFlash;
        look.floorRelY.value = floorRelY;
      }
    },
    dispose() {
      for (const { mesh, geometry, look } of layers) {
        scene.remove(mesh);
        geometry.dispose();
        look.material.dispose();
      }
      quad.dispose();
    },
  };
}
