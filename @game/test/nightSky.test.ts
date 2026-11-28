import assert from "node:assert/strict";
import test from "node:test";
import type { CelestialFrame } from "../contract/GameBridge";
import { loadBsc5Catalogue } from "../src/sky/fn/bsc5";
import { createSkyLight, setSkyLight } from "../src/sky/fn/skyLight";
import { bennettRefractionRad, bvToLinearRgb, irradianceRatioFromMag, opticalAirMass } from "../src/sky/fn/starColor";
import { createDaylight } from "../src/sky/service/Daylight";

test("Yale BSC5 catalogue decodes 9,096 real J2000 stars with Sirius brightest and physical B-V colours", () => {
  const cat = loadBsc5Catalogue();
  assert.equal(cat.count, 9096);
  assert.equal(cat.dirs.length, cat.count * 3);
  assert.equal(cat.mags.length, cat.count);
  assert.equal(cat.colors.length, cat.count * 3);

  // Sorted brightest first: index 0 is Sirius (V = -1.46, RA ~ 101.29 deg, Dec ~ -16.72 deg).
  assert.ok(Math.abs(cat.mags[0] - -1.46) < 0.02, `expected Sirius mag -1.46, got ${cat.mags[0]}`);
  const sx = cat.dirs[0], sy = cat.dirs[1], sz = cat.dirs[2];
  const sLen = Math.hypot(sx, sy, sz);
  assert.ok(Math.abs(sLen - 1) < 1e-5);
  const sDecDeg = (Math.asin(sz) * 180) / Math.PI;
  assert.ok(Math.abs(sDecDeg - -16.72) < 0.1, `expected Sirius Dec -16.72, got ${sDecDeg}`);

  // B-V colour check: blue O/B star (-0.2) has b > r; red M giant (+1.85, Betelgeuse) has r > b.
  const [br, , bb] = bvToLinearRgb(-0.2);
  const [rr, , rb] = bvToLinearRgb(1.85);
  assert.ok(bb > br, "blue star should have B > R");
  assert.ok(rr > rb * 2, "red giant should have R >> B");
});

test("unified sky irradiance, airmass extinction, and Bennett refraction behave physically", () => {
  assert.ok(Math.abs(irradianceRatioFromMag(-26.74) - 1) < 1e-9);
  const fullMoon = irradianceRatioFromMag(-12.74);
  assert.ok(fullMoon > 2e-6 && fullMoon < 3e-6, `unexpected full moon ratio ${fullMoon}`);

  const zenithSea = opticalAirMass(Math.PI / 2, 0);
  const zenithSpace = opticalAirMass(Math.PI / 2, 120_000);
  assert.ok(Math.abs(zenithSea - 1.0) < 0.01);
  assert.ok(zenithSpace < 1e-4, `expected ~0 airmass in space, got ${zenithSpace}`);

  const horizRefrDeg = (bennettRefractionRad(0, 0) * 180) / Math.PI;
  assert.ok(horizRefrDeg > 0.45 && horizRefrDeg < 0.65, `expected ~0.57 deg horizon refraction, got ${horizRefrDeg}`);
  assert.equal(bennettRefractionRad(0, 120_000), 0);
});

test("skySide stays warmer/brighter than skyAnti across elevations and Full Moon never steals Golden-Hour Sun", () => {
  const optics = {
    wavelengths: [650, 550, 450],
    cleanAir: [5.8e-6, 13.5e-6, 33.1e-6],
    cleanAirHeight: 8400,
  };
  const air = {
    haze: 0.04,
    top: 1600,
    thickness: 1600,
    veil: 0.01,
    spectrum: [1, 1, 1] as [number, number, number],
    albedo: [0.9, 0.9, 0.9] as [number, number, number],
  };
  const light = createSkyLight();
  const lum = (c: { r: number; g: number; b: number }) => 0.2126 * c.r + 0.7152 * c.g + 0.0722 * c.b;
  for (const deg of [0.5, 2, 5, 25, 60]) {
    const rad = (deg * Math.PI) / 180;
    setSkyLight(light, [Math.cos(rad), Math.sin(rad), 0], 100, air, optics);
    assert.ok(
      lum(light.skySide.value) >= lum(light.skyAnti.value) && light.skySide.value.r >= light.skyAnti.value.r,
      `at ${deg}° expected skySide >= skyAnti, got side=${JSON.stringify(light.skySide.value)} anti=${JSON.stringify(light.skyAnti.value)}`,
    );
  }

  const daylight = createDaylight(4000, optics, 6_371_000);
  const fullMoonCelestial: CelestialFrame = {
    j2000X: [1, 0, 0],
    j2000Y: [0, 1, 0],
    j2000Z: [0, 0, 1],
    j2000EcefX: [1, 0, 0],
    j2000EcefY: [0, 1, 0],
    j2000EcefZ: [0, 0, 1],
    earthApex: [1, 0, 0],
    moonSunward: [0, 1, 0],
    moonIllumination: 1.0,
    moonAngularRadius: 0.0046,
    lunarEclipsePenumbra: 0,
    lunarEclipseUmbra: 0,
    solarEclipseCoverage: 0,
    planets: [],
    comets: [],
    showers: [],
  };
  daylight.turnMoon([-0.7071, 0.7071, 0]);
  daylight.turn([Math.cos(0.03), 0.03, 0], 100);
  daylight.turnCelestial(fullMoonCelestial, 100, 0);
  assert.ok(daylight.nodes.sunDirection.value.x > 0.9, `Full Moon stole Golden-Hour Sun at +1.7°: dir=${daylight.nodes.sunDirection.value.toArray()}`);

  // Once deep into night, Full Moon cleanly takes primary directional lighting.
  daylight.turn([Math.cos(-0.35), -0.35, 0], 100);
  daylight.turnCelestial(fullMoonCelestial, 100, 1);
  assert.ok(daylight.nodes.sunDirection.value.y > 0.65 && lum(daylight.nodes.moonLight.value) > 0.05, "Full Moon should light midnight terrain & clouds");

  // DREV-030: partial solar eclipse dims direct irradiance linearly (1 - cov) once while keeping un-eclipsed photosphere
  // radiance (`sunDisc`) constant for geometric disc masking, and refracts Moon identically to Sun near the horizon.
  const lowSun: [number, number, number] = [Math.cos(0.05), Math.sin(0.05), 0];
  setSkyLight(light, lowSun, 100, air, optics, 0);
  const fullDiscLum = lum(light.sunDisc.value);
  const fullDirectLum = lum(light.sunLight.value);
  setSkyLight(light, lowSun, 100, air, optics, 0.5);
  assert.ok(Math.abs(lum(light.sunDisc.value) - fullDiscLum) < 1e-6, "un-eclipsed photosphere sunDisc must not dim uniformly during partial eclipse");
  assert.ok(Math.abs(lum(light.sunLight.value) - fullDirectLum * 0.5) < 1e-5, "direct solar irradiance must scale linearly with (1 - coverage) once");
  daylight.turn(lowSun, 100);
  daylight.turnMoon(lowSun);
  daylight.turnCelestial({ ...fullMoonCelestial, solarEclipseCoverage: 1.0, moonAngularRadius: 0.0049 }, 100, 2);
  assert.ok(daylight.nodes.skySun.value.distanceTo(daylight.nodes.skyMoon.value) < 1e-6, "co-aligned low-horizon Sun & Moon must receive identical Bennett refraction");
  assert.ok(Math.abs(daylight.nodes.moonState.value.z - 0.0049) < 1e-6, "moonState.z must carry angular radius for geometric eclipse mask");
});
