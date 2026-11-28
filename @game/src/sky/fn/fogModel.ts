// Physically-driven boundary-layer volumetric fog model: derives valley/radiation fog density, inversion
// scale height, and atmospheric aerosol crepuscular-ray scattering directly from C++ weather & terrain state.

export interface FogInputs {
  temperatureC: number;
  humidity: number;        // 0..1 relative humidity
  rainMmH: number;         // mm/h
  snowMmH: number;         // mm/h
  windSpeed: number;       // m/s
  dust: number;            // 0..1 atmospheric dust load
  dustStorm?: number;      // 0..1 active saltation dust/sandstorm (haboob) intensity
  hurricaneWind?: number;  // 0..1 hurricane eyewall spray fury
  airHaze: number;         // atmospheric haze optical depth
  sunY: number;            // sin(solar elevation)
  activeLightY?: number;   // sin(active primary celestial light elevation: Sun by day, Moon by night)
  activeLightLum?: number; // linear luminance of active directional light (gates lunar god-rays cleanly)
  cloudCover: number;      // 0..1 overhead cloud cover
  seaLevel: number;        // world Y of sea level (m)
  groundY: number | null;  // world Y of ground under eye (m)
  eyeAltAboveSea: number;  // eye altitude above sea level (m)
  plain: boolean;
}

export interface FogState {
  // Exponential valley / radiation / precipitation / dust-storm fog extinction at fogFloorY (1/m).
  valleySigma: number;
  // Scale height of the valley / inversion / haboob fog layer (m).
  valleyScaleH: number;
  // Subtle boundary-layer aerosol extinction (1/m) that carries volumetric crepuscular sunbeams.
  airSigma: number;
  // World-space Y anchor (m) of the valley fog floor.
  floorWorldY: number;
  // Maximum raymarch range (m).
  maxRange: number;
  // Scattering albedo tint (cool mist vs warm Saharan amber/terracotta sandstorm vs slate hurricane spray).
  tint: [number, number, number];
  // True when volumetric fog is visible and the pass should execute.
  active: boolean;
}

const clamp = (x: number, lo: number, hi: number) => Math.max(lo, Math.min(hi, x));
const smooth = (e0: number, e1: number, x: number) => {
  const t = clamp((x - e0) / (e1 - e0), 0, 1);
  return t * t * (3 - 2 * t);
};

// Exact Magnus-Tetens dew-point depression T - Td (°C) from air temperature (°C) and relative humidity [0.01..1].
export function dewPointDepression(temperatureC: number, humidity: number): number {
  const rh = clamp(humidity, 0.01, 1.0);
  const gamma = Math.log(rh) + (17.625 * temperatureC) / (243.04 + temperatureC);
  const dewPoint = (243.04 * gamma) / (17.625 - gamma);
  return Math.max(0, temperatureC - dewPoint);
}

export function computeFogState(input: FogInputs): FogState {
  if (input.plain || input.eyeAltAboveSea > 14000) {
    return { valleySigma: 0, valleyScaleH: 120, airSigma: 0, floorWorldY: input.seaLevel, maxRange: 3200, tint: [1, 1, 1], active: false };
  }

  const depression = dewPointDepression(input.temperatureC, input.humidity);
  const dewFactor = smooth(6.2, 0.6, depression);
  const calmFactor = smooth(13.0, 2.2, input.windSpeed);
  const coolTime = 0.38 + 0.62 * smooth(0.32, -0.04, input.sunY);
  const radiationFog = dewFactor * (0.28 + 0.72 * calmFactor) * coolTime;

  const precip = Math.max(0, input.rainMmH) + Math.max(0, input.snowMmH) * 1.4;
  const precipFog = smooth(0.25, 14.0, precip);
  const hurricaneSpray = clamp(input.hurricaneWind ?? 0, 0, 1);
  const dustWall = clamp(input.dustStorm ?? 0, 0, 1);

  const coastalNear = smooth(450, 20, Math.abs((input.groundY ?? input.seaLevel) - input.seaLevel));
  const marineMist = coastalNear * smooth(0.62, 0.94, input.humidity) * 0.26;

  const valleyWeight = clamp(radiationFog * 0.85 + precipFog * 0.95 + hurricaneSpray * 0.90 + marineMist, 0, 1.45);
  const mistSigma = valleyWeight > 0.01 ? (0.00008 + 0.00155 * valleyWeight * valleyWeight) : 0;
  // Desert haboob / sandstorm wall builds dense amber-ochre extinction up to 0.0038 1/m (~260 m visibility!).
  const dustSigma = dustWall > 0.02 ? (0.00025 + 0.0035 * dustWall * dustWall) : 0;
  const valleySigma = Math.max(mistSigma, dustSigma);
  const valleyScaleH = Math.max(
    75 + 125 * precipFog + 85 * hurricaneSpray + 65 * smooth(0.35, 0.95, input.cloudCover),
    dustWall > 0.02 ? (140 + 280 * dustWall) : 75,
  );

  // Scattering tint: cool slate-blue in heavy storms/hurricanes, warm terracotta-ochre in dust storms!
  const stormCool = clamp(precipFog * 0.55 + hurricaneSpray * 0.7, 0, 1);
  const r0 = 1.0 - 0.14 * stormCool;
  const g0 = 1.0 - 0.08 * stormCool;
  const b0 = 1.0 + 0.04 * stormCool;
  const tint: [number, number, number] = [
    r0 + (1.28 - r0) * dustWall,
    g0 + (0.76 - g0) * dustWall,
    b0 + (0.40 - b0) * dustWall,
  ];

  const humAir = smooth(0.35, 0.95, input.humidity);
  const hazeLoad = clamp(input.airHaze * 1.2 + input.dust * 0.65 + dustWall * 1.1 + humAir * 0.35 + precipFog * 0.6, 0.06, 1.8);
  const lowSunBoost = 1.0 + 0.45 * smooth(0.35, 0.02, input.sunY) * smooth(-0.08, 0.01, input.sunY);
  const airSigma = (0.000022 + 0.000058 * hazeLoad) * lowSunBoost;

  const localFloor = input.groundY !== null ? input.groundY - 12 : input.seaLevel;
  const floorWorldY = localFloor;

  const altAtten = smooth(11500, 4500, input.eyeAltAboveSea);
  const finalValley = valleySigma * altAtten;
  const lightY = input.activeLightY ?? input.sunY;
  const lightPower = input.activeLightLum === undefined ? 1 : smooth(0.01, 0.06, input.activeLightLum);
  const lightUp = smooth(-0.04, 0.02, lightY) * lightPower;
  const finalAir = airSigma * altAtten * lightUp;
  const active = (finalValley + finalAir) > 1e-6;

  return {
    valleySigma: finalValley,
    valleyScaleH,
    airSigma: finalAir,
    floorWorldY,
    maxRange: 3400,
    tint,
    active,
  };
}
