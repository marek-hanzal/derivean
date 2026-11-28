import { test } from "node:test";
import assert from "node:assert/strict";
import type { GlobalWeatherMap, SphereWorldInfo } from "../contract/GameBridge";
import { classifyClimateZone, createGlobeLookup } from "../src/map/fn/globeLookup";
import { globeReliefRadius, greatCircleKm, latLonFromUnit, projectToScreen, raySphereHit, unitFromLatLon } from "../src/map/fn/globeMath";
import { sampleGlobalWeather, weatherOutlook } from "../src/map/fn/weatherReadout";
import type { Extent, GlobeView } from "../src/map/type/GlobeView";

test("raySphereHit and projectToScreen round-trip accurately anywhere on the 3D globe", () => {
  const extent: Extent = [1280, 720];
  const view: GlobeView = { lat: 0.42, lon: -1.15, distance: 2.4 };

  // Centre of viewport hits the exact camera target lat/lon on S².
  const centre = raySphereHit(view, extent, extent[0] / 2, extent[1] / 2);
  assert.ok(centre, "centre pixel must intersect the globe");
  const centreLL = latLonFromUnit(centre);
  assert.ok(Math.abs(centreLL.lat - view.lat) < 1e-6 && Math.abs(centreLL.lon - view.lon) < 1e-6);

  // Corner pixel in deep space misses the globe cleanly.
  assert.equal(raySphereHit(view, extent, 2, 2), null, "outer space corner must not hit the sphere");

  // Any front-hemisphere point projects to screen and ray-casts back to itself.
  for (const [dLat, dLon] of [[0.25, 0.35], [-0.3, -0.4], [0.45, -0.15]]) {
    const target = unitFromLatLon(view.lat + dLat, view.lon + dLon);
    const screen = projectToScreen(view, extent, target);
    assert.ok(screen.visible, "front hemisphere target must be visible");
    const back = raySphereHit(view, extent, screen.x, screen.y);
    assert.ok(back, "projected front pixel must hit the sphere");
    const dot = target[0] * back[0] + target[1] * back[1] + target[2] * back[2];
    assert.ok(dot > 0.999999, `round-trip dot=${dot}`);
  }

  // Opposite side of the globe (antipode) is occluded behind the horizon.
  const backSide = unitFromLatLon(-view.lat, view.lon + Math.PI);
  assert.equal(projectToScreen(view, extent, backSide).visible, false);

  // Great-circle distance to antipode equals half the Earth's circumference.
  const km = greatCircleKm([1, 0, 0], [-1, 0, 0], 6371000);
  assert.ok(Math.abs(km - Math.PI * 6371) < 1e-3);
});

test("displaced globe mesh pick hits 5x-exaggerated summit accurately at close zoom (DREV-033)", () => {
  const radius = 6_371_000;
  // Build a small local triangle patch around a 3853 m peak at (lat=0.1, lon=0.1).
  const peak = unitFromLatLon(0.1, 0.1);
  const v1 = unitFromLatLon(0.08, 0.08);
  const v2 = unitFromLatLon(0.08, 0.12);
  const v3 = unitFromLatLon(0.12, 0.12);
  const v4 = unitFromLatLon(0.12, 0.08);
  const verts = [peak, v1, v2, v3, v4];
  const positions = new Float32Array(verts.flat());
  const elevations = new Float32Array([3853, 0, 0, 0, 0]);
  const indices = new Uint32Array([0, 1, 2, 0, 2, 3, 0, 3, 4, 0, 4, 1]);
  const sphere = {
    radius,
    seaLevel: 0,
    globe: {
      positions,
      normals: positions,
      colors: new Float32Array(verts.length * 3),
      elevations,
      indices,
      ocean: new Float32Array([0, 0, 0, 0, 0]),
    },
  } as unknown as SphereWorldInfo;
  const lookup = createGlobeLookup(sphere);
  const extent: Extent = [1280, 720];
  // Oblique close zoom (distance = 1.045, ~0.8° offset inside the 40° FOV) where unit-sphere picking misses by kilometres.
  const view: GlobeView = { lat: 0.09, lon: 0.09, distance: 1.045 };
  const peakR = globeReliefRadius(3853, false, 0, radius);
  assert.ok(Math.abs(lookup.surfaceRadius(peak) - peakR) < 1e-5);
  const screen = projectToScreen(view, extent, peak, peakR);
  assert.ok(screen.visible, "displaced peak must be visible at close zoom");
  const unitPick = raySphereHit(view, extent, screen.x, screen.y)!;
  assert.ok(greatCircleKm(peak, unitPick, radius) > 3.0, "unit-sphere pick misses displaced summit by > 3 km");
  const picked = lookup.pick(view, extent, screen.x, screen.y);
  assert.ok(picked, "displaced pick must hit summit triangle");
  const missKm = greatCircleKm(peak, picked, radius);
  assert.ok(missKm < 0.05, `expected displaced summit pick miss < 0.05 km, got ${missKm.toFixed(3)} km`);
});

test("map weather readout uses authoritative storm kind, wind-from direction, live temp & annual belts (DREV-043)", () => {
  const w = 8, h = 4;
  const data = new Uint8Array(w * h * 2 * 4);
  // Encode: cloud 90%, heavy precip (norm=0.8 -> 15.36 mm/h), 1008 hPa, 90% RH; wind (E=0, N=+36 m/s -> blowing FROM South), live temp -5 C.
  for (let j = 0; j < h; j++) {
    for (let i = 0; i < w; i++) {
      const top = (j * w + i) * 4;
      const bot = ((j + h) * w + i) * 4;
      data[top + 0] = 230;
      data[top + 1] = 204;
      data[top + 2] = Math.round(((1008 - 930) / 120) * 255);
      data[top + 3] = 230;
      data[bot + 0] = 128; // windE ~ 0
      data[bot + 1] = Math.round((0.5 + 36 / 130) * 255); // windN ~ +36 m/s northward flow
      data[bot + 2] = Math.round(((-5 + 45) / 90) * 255); // live temp -5 C
      data[bot + 3] = 128;
    }
  }
  const gw: GlobalWeatherMap = {
    width: w,
    height: h * 2,
    data,
    storms: [{ kind: 3, center: unitFromLatLon(0, 0), radiusMaxKm: 20, radiusOuterKm: 120, maxWind: 36, intensity: 0.9 }],
  };
  const sample = sampleGlobalWeather(gw, 0, 0, 6_371_000)!;
  assert.equal(sample.system, "SUPER", "36 m/s supercell must not be labeled HURR");
  assert.equal(sample.dir, "S", "northward flow (+N) must report meteorological wind-from direction S");
  assert.ok(Math.abs(sample.tempC - -5) < 0.6, `expected live temp ~-5 C, got ${sample.tempC}`);
  const outlook = weatherOutlook(gw, unitFromLatLon(0.5, 0.5), [1, 0, 0], 6_371_000, sample, sample.tempC, false);
  assert.equal(outlook, "Blizzard / Snow squall", "live sub-zero temperature must produce snow/blizzard outlook");
  // Climate belt must not emit ungrounded monthly Köppen letter codes.
  assert.equal(classifyClimateZone(24, 2000, false, true), "Wet tropical");
});
