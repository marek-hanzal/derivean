import { test } from "node:test";
import assert from "node:assert/strict";
import { greatCircleKm, latLonFromUnit, projectToScreen, raySphereHit, unitFromLatLon } from "../src/map/fn/globeMath";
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
