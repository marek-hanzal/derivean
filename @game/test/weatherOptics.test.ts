import assert from "node:assert/strict";
import { describe, it } from "node:test";
import type { CloudField, StormFrame } from "../contract/GameBridge";
import { computeRainbowParams } from "../src/sky/fn/rainbowOptics";
import { precipAltitudeScale, stormLightningPlacement } from "../src/weather/fn/weatherHeight";

function makeRainField(rainAtIndex: (ix: number, iz: number) => number): CloudField {
  const cells = 8;
  const total = cells * cells;
  const rain = new Float32Array(total);
  for (let iz = 0; iz < cells; iz++) {
    for (let ix = 0; ix < cells; ix++) {
      rain[iz * cells + ix] = rainAtIndex(ix, iz) / 3600;
    }
  }
  const zeros = () => new Float32Array(total);
  const band = () => ({
    cover: zeros(), base: zeros(), top: zeros(), depth: zeros(), ice: zeros(),
    windX: zeros(), windZ: zeros(), genus: new Uint8Array(total),
  });
  return {
    origin: [-48000, -48000],
    cell: 12000,
    cells,
    time: 0,
    bands: [band(), band(), band()],
    heaping: zeros(),
    rain,
    snow: zeros(),
    snowpack: zeros(),
    snowLadder: new Float32Array(total * 8),
    snowLine: zeros(),
    seaLevel: 0,
    aerosolDepth: zeros(),
    hazeDepth: zeros(),
    hazeTop: zeros(),
    hazeThickness: 2200,
    hazeColour: new Float32Array(total * 5),
    ashAloft: zeros(),
    ashLevel: zeros(),
  };
}

describe("DREV-021: precipitation ceiling & storm-space lightning", () => {
  it("cuts off rain and snow above cloud base and dust above 2.5 km AGL", () => {
    assert.equal(precipAltitudeScale(800, 0, 1400, "rain"), 1);
    assert.equal(precipAltitudeScale(1430, 0, 1400, "rain"), 0);
    assert.equal(precipAltitudeScale(30000, 0, 1400, "snow"), 0);
    const mid = precipAltitudeScale(1365, 0, 1400, "rain");
    assert.ok(mid > 0 && mid < 1, `expected smooth cloud-base transition, got ${mid}`);
    assert.equal(precipAltitudeScale(500, 0, null, "dust"), 1);
    assert.equal(precipAltitudeScale(2600, 0, null, "dust"), 0);
  });

  it("anchors lightning in storm space with downward skyDir when flying at 30 km", () => {
    const low = stormLightningPlacement([500, 10, 500], 0, undefined, 0, 0.25, 0.5, 0.5, 0.5, 0.5);
    const high = stormLightningPlacement([500, 30000, 500], 0, undefined, 0, 0.25, 0.5, 0.5, 0.5, 0.5);
    assert.equal(low.bot[0], high.bot[0]);
    assert.equal(low.bot[2], high.bot[2]);
    assert.equal(low.top[1], high.top[1]);
    assert.ok(low.skyDir[1] > 0.2, `ground observer should see lightning upward, got ${low.skyDir[1]}`);
    assert.ok(high.skyDir[1] < -0.9, `30 km observer must see lightning below (skyDir.y < 0), got ${high.skyDir[1]}`);

    const storm: StormFrame = {
      kind: 3, intensity: 0.9, distance: 800, radiusMax: 30000, vorticity: 0.001,
      dustStorm: 0, lightningRate: 0.9, hurricaneWind: 0,
      tornadoStrength: 0.85, tornadoPos: [2200, 120, -1400], tornadoRadius: 45,
    };
    const torA = stormLightningPlacement([0, 50, 0], 100, storm, 0, 0.1, 0.2, 0.3, 0.4, 0.5);
    const torB = stormLightningPlacement([1800, 50, -900], 100, storm, 0, 0.1, 0.2, 0.3, 0.4, 0.5);
    assert.equal(torA.bot[0], torB.bot[0], "supercell bolt X must not shift with observer");
    assert.equal(torA.bot[2], torB.bot[2], "supercell bolt Z must not shift with observer");
  });
});

describe("DREV-027: rainbow direct-sun piercing & rain-curtain distance gate", () => {
  it("suppresses rainbow when solid overcast blocks the Sun behind the observer even with a clear overhead gap", () => {
    const blocked = computeRainbowParams({
      fxShown: true,
      outdoors: true,
      sunDir: [0.85, 0.35, 0],
      solarEclipse: 0,
      rainNow: 4.0,
      recentRain: 4.0,
      temperatureC: 18,
      humidity: 0.9,
      eyeX: 0,
      eyeZ: 0,
      eyeAlt: 50,
      dustStorm: 0,
      hurricaneWind: 0,
      overhead: [0.0, 0.0],
      sunBehind: [0.98, 12.0],
    });
    assert.equal(blocked[0], 0, `expected zero rainbow under solid behind-observer overcast, got ${blocked[0]}`);
  });

  it("gates distant-only rain curtain rainbows starting at the curtain distance instead of 22 m", () => {
    // Sun is in +X, so antisolar direction is -X. Put rain only in cell x=3 (-12 km .. 0), dry at origin (x=4).
    const field = makeRainField((ix, iz) => (ix === 3 && iz === 4 ? 6.0 : 0));
    const distant = computeRainbowParams({
      fxShown: true,
      outdoors: true,
      sunDir: [0.92, 0.38, 0],
      solarEclipse: 0,
      rainNow: 0,
      recentRain: 0,
      temperatureC: 18,
      humidity: 0.55,
      eyeX: 1500,
      eyeZ: 1000,
      eyeAlt: 50,
      dustStorm: 0,
      hurricaneWind: 0,
      overhead: [0.1, 0.2],
      sunBehind: [0.0, 0.0],
      field,
    });
    assert.ok(distant[0] > 0.1, `expected visible distant rainbow, got ${distant[0]}`);
    assert.ok(distant[3] >= 2000, `expected rain-curtain start >= 2000 m, got ${distant[3]}`);
  });
});
