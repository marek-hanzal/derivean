import assert from "node:assert/strict";
import test from "node:test";
import { loadBsc5Catalogue } from "../src/sky/fn/bsc5";
import { bennettRefractionRad, bvToLinearRgb, irradianceRatioFromMag, opticalAirMass } from "../src/sky/fn/starColor";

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
