import assert from "node:assert/strict";
import test from "node:test";
import { computeFogState, dewPointDepression } from "../src/sky/fn/fogModel";

test("volumetric fog model responds physically to dew point, rain, wind, altitude, and plain mode", () => {
  assert.ok(dewPointDepression(15, 1.0) < 0.01, "100% RH must have ~0°C dew-point depression");
  assert.ok(dewPointDepression(25, 0.3) > 15, "dry desert air must have wide dew-point depression");

  const base = {
    temperatureC: 12,
    humidity: 0.94,
    rainMmH: 0,
    snowMmH: 0,
    windSpeed: 1.5,
    dust: 0.05,
    airHaze: 0.08,
    sunY: 0.06,
    cloudCover: 0.3,
    seaLevel: 0,
    groundY: 120,
    eyeAltAboveSea: 122,
    plain: false,
  };

  const dawnMist = computeFogState(base);
  const dryDesert = computeFogState({ ...base, temperatureC: 34, humidity: 0.22, sunY: 0.75, windSpeed: 10 });
  const rainStorm = computeFogState({ ...base, rainMmH: 10, windSpeed: 12 });
  const haboob = computeFogState({ ...base, temperatureC: 38, humidity: 0.16, windSpeed: 26, dust: 0.85, dustStorm: 0.9 });
  const hurricane = computeFogState({ ...base, rainMmH: 22, windSpeed: 48, hurricaneWind: 0.92 });
  const spaceView = computeFogState({ ...base, eyeAltAboveSea: 16000 });
  const plainMode = computeFogState({ ...base, plain: true });

  assert.equal(dawnMist.active, true);
  assert.ok(dawnMist.valleySigma > 0.0004, `humid calm dawn must build valley fog (${dawnMist.valleySigma})`);
  assert.equal(dryDesert.valleySigma, 0, "hot dry desert noon must not spawn valley fog");
  assert.ok(dryDesert.airSigma > 0 && dryDesert.airSigma < 0.0001, "clear air keeps subtle god-ray aerosol");
  assert.ok(rainStorm.valleySigma > dawnMist.valleySigma * 0.8 && rainStorm.valleyScaleH > dawnMist.valleyScaleH);
  assert.ok(haboob.valleySigma > 0.003 && haboob.valleyScaleH >= 240, "haboob dust storm must raise a dense tall dust wall");
  assert.ok(haboob.tint[0] > 1.15 && haboob.tint[2] < 0.55, `haboob tint must be warm terracotta-amber (${haboob.tint})`);
  assert.ok(hurricane.valleySigma > rainStorm.valleySigma, "hurricane eyewall spray must thicken volumetric storm mist");
  assert.equal(spaceView.active, false, "stratospheric/space view must skip fog pass completely");
  assert.equal(plainMode.active, false, "plain relief shading must disable fog pass");
});
