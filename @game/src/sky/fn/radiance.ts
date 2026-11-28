// Cohesive physically-based atmospheric sky, lunar Rayleigh/Mie dome, mesospheric airglow, spherical orbital limb,
// dual-scale extinction, solar disc/corona, and J2000 Milky Way radiative transfer (~240 lines).
import {
  Fn, If, abs, asin, atan, clamp, dot, exp, float, fract, length, max, min, mix, positionWorldDirection, pow, select, smoothstep,
  sqrt, texture, vec2, vec3,
} from "three/tsl";
import type { Node, Texture } from "three/webgpu";
import { SkyLutHeight } from "../service/SkyLut";
import type { SkyNodes } from "../type/SkyNodes";

const TwoPi = Math.PI * 2;

// Exact spherical horizon depression angle sin(dip) = -sqrt(2*R*h + h^2) / (R + h) at eye altitude h.
export function horizonDip(sky: SkyNodes) {
  const r = max(sky.sphereRadius, 1);
  const h = max(sky.eyeAltitude, 0);
  const sinDip = sqrt(h.mul(r.mul(2).add(h))).div(r.add(h)).negate();
  return select(sky.sphereRadius.greaterThan(0), sinDip, float(-0.02));
}

// Kasten-Young unscaled optical airmass along view direction (1 at zenith, ~30 at 0° horizon).
function rawAirMass(direction: Node<"vec3">) {
  const sinAlt = max(direction.y, 0.015);
  const deg = asin(clamp(sinAlt, 0, 1)).mul(180 / Math.PI);
  return float(1).div(sinAlt.add(float(0.50572).mul(pow(deg.add(6.07995), -1.6364))));
}

// Kasten-Young optical airmass along a view direction, scaled by eye altitude Rayleigh density (0 in space).
export function skyAirMass(sky: SkyNodes, direction: Node<"vec3">) {
  return rawAirMass(direction).mul(sky.atmosphereScale);
}

// Dual-scale atmospheric spectral transmittance for stars, Milky Way, planets, and comets:
// - Rayleigh clean air & Chappuis ozone thin with scale height H_R = 8.4 km (`atmosphereScale`).
// - Boundary-layer humidity/dust haze thins rapidly with scale height H_haze = 1.8 km so climbing a 3-4 km
//   dry mountain peak dramatically clears faint stars & Milky Way dust lanes compared to humid sea level!
// - At high altitude / orbit, rays grazing the curved planetary limb pick up tangent Chapman extinction.
export function skyTransmittance(sky: SkyNodes, direction: Node<"vec3">) {
  const mRaw = rawAirMass(direction);
  const mRay = mRaw.mul(sky.atmosphereScale);
  const hazeScale = exp(max(sky.eyeAltitude, 0).div(-1800));
  const mHaze = mRaw.mul(hazeScale);

  const tauR = sky.airClean.xyz.mul(sky.airClean.w);
  // Match Daylight.transmit()'s actual column haze optical depth (haze/thickness * top + veil) without 2x inflation.
  const tauHaze = sky.airHazeSpectrum.mul(sky.airHaze.x.mul(sky.airHaze.y).add(sky.airHaze.z));
  const tauO3 = vec3(0.022, 0.036, 0.002);

  // Tangent grazing extinction through Earth's curved atmospheric shell when viewing near the depressed limb from altitude.
  const r = max(sky.sphereRadius, 1);
  const h = max(sky.eyeAltitude, 0);
  const rEye = r.add(h);
  const dyDown = min(direction.y, 0);
  const hMin = rEye.mul(sqrt(max(float(0), float(1).sub(dyDown.mul(dyDown))))).sub(r);
  const limbFactor = select(
    sky.sphereRadius.greaterThan(1000).and(h.greaterThan(1000)).and(direction.y.lessThan(0)),
    exp(max(hMin, 0).div(-8400)).mul(6.5),
    float(0),
  );

  const totalTau = tauR.add(tauO3).mul(mRay.add(limbFactor)).add(tauHaze.mul(mHaze));
  return exp(totalTau.negate());
}

// Physically-based clear sky radiance along `direction`:
// 1. Daytime & twilight Rayleigh zenith-to-horizon scattering, Mie solar aureole, Belt of Venus & Earth's shadow.
// 2. Moonlit Rayleigh + Mie steel-blue night sky dome (stronger in humid/dusty low air, vanishes during lunar eclipse / space).
// 3. Mesospheric ~90 km OI/OH night airglow (van Rhijn horizon band from ground; thin emerald shell from orbit).
// 4. Closed-form spherical planetary atmospheric limb when flying at stratospheric / orbital altitudes!
export function skyRadiance(sky: SkyNodes, direction: Node<"vec3">) {
  const atm = sky.atmosphereScale;
  const h = max(sky.eyeAltitude, 0);
  const hazeScale = exp(h.div(-1800));
  const hazeLoad = clamp(sky.airHaze.x.mul(2200).add(sky.airHaze.z), 0, 1.2);
  const up = max(direction.y, 0);
  const toSun = dot(direction, sky.skySun);

  // 1. Solar Rayleigh + Mie vertical gradient (horizon thickens as airmass grows near 0° elevation).
  const rayleighMix = exp(up.mul(-3.6)).oneMinus();
  const baseDome = mix(sky.skyHorizon, sky.skyZenith, rayleighMix);

  const g = float(0.76);
  const g2 = g.mul(g);
  const hg = g2.oneMinus().div(pow(max(float(0.03), float(1).add(g2).sub(g.mul(2).mul(toSun))), 1.5)).mul(0.075);
  const horizonBand = exp(up.mul(-6.5)).mul(pow(max(toSun.mul(0.5).add(0.5), 0), 2.5));

  const civilTwilight = smoothstep(-0.08, -0.015, sky.skySun.y).mul(smoothstep(0.04, -0.005, sky.skySun.y));
  const antiSun = pow(max(toSun.negate(), 0), 1.4);
  const shadowTop = clamp(sky.skySun.y.negate().mul(1.6).add(0.03), 0.02, 0.14);
  const earthShadow = smoothstep(shadowTop.add(0.06), shadowTop.sub(0.03), up).mul(antiSun).mul(civilTwilight);
  const venusArch = exp(up.sub(shadowTop.add(0.06)).div(0.11).pow(2).negate()).mul(antiSun).mul(civilTwilight);
  const horizonLum = max(sky.skyHorizon.r, max(sky.skyHorizon.g, sky.skyHorizon.b));

  const solarDome = baseDome
    .mul(earthShadow.mul(0.55).oneMinus())
    .add(vec3(0.95, 0.44, 0.48).mul(horizonLum).mul(venusArch).mul(0.28))
    .add(sky.skyGlow.mul(horizonBand).mul(0.58))
    .add(sky.skyGlow.mul(hg).mul(0.45).mul(smoothstep(-0.08, 0.05, sky.skySun.y)));

  // 2. Physical moonlit Rayleigh + Mie night sky scatter: Full Moon casts a cool indigo-silver veil across
  // the lower atmosphere & a silky Mie glow around the Moon (stronger in humid air, vanishes in lunar umbra / space).
  const moonIllum = sky.moonState.x;
  const moonUmbra = sky.moonState.y;
  const moonPhase = pow(max(moonIllum, 0), 1.35).mul(float(1).sub(moonUmbra.mul(0.92)));
  const moonElev = smoothstep(0.0, 0.22, sky.skyMoon.y);
  const nightGate = smoothstep(0.02, -0.09, sky.skySun.y);
  const toMoon = dot(direction, sky.skyMoon);
  const moonRayPhase = float(0.75).mul(float(1).add(toMoon.mul(toMoon)));
  const moonMieWide = exp(max(float(0), float(1).sub(toMoon)).mul(-9.0)).mul(0.45)
    .add(exp(max(float(0), float(1).sub(toMoon)).mul(-2.2)).mul(0.18));
  const moonHazeGain = float(1).add(hazeLoad.mul(hazeScale).mul(2.4));
  const moonDomeColor = mix(vec3(0.015, 0.026, 0.048), vec3(0.0045, 0.0095, 0.023), rayleighMix);
  const moonDome = moonDomeColor
    .mul(moonRayPhase.mul(0.65).add(moonMieWide.mul(moonHazeGain)))
    .mul(moonPhase)
    .mul(moonElev)
    .mul(nightGate);

  // 3. Subtle mesospheric ~90 km night airglow (OI 557.7 nm pale emerald + OH warm horizon band) via van Rhijn effect.
  const vanRhijn = exp(up.mul(-7.5)).mul(0.75).add(0.25);
  const airglowGround = vec3(0.0014, 0.0032, 0.0024).mul(vanRhijn).mul(nightGate).mul(smoothstep(75000, 12000, h));

  // 4. True spherical planetary atmospheric limb when flying high (stratosphere / mesosphere / low orbit):
  // Closed-form tangent closest-approach altitude hMin for rays grazing the curved planet below local horizontal!
  const r = max(sky.sphereRadius, 1);
  const rEye = r.add(h);
  const dip = horizonDip(sky);
  const aboveEarth = smoothstep(dip.sub(0.006), dip.add(0.006), direction.y);
  const dyDown = min(direction.y, 0);
  const tTang = rEye.mul(dyDown.negate());
  const hMin = rEye.mul(sqrt(max(float(0), float(1).sub(dyDown.mul(dyDown))))).sub(r);
  const limbN = vec3(direction.x.mul(tTang), rEye.add(direction.y.mul(tTang)), direction.z.mul(tTang)).normalize();
  const limbSun = dot(limbN, sky.skySun);
  const limbDay = smoothstep(-0.14, 0.22, limbSun).mul(sky.solarEclipse.oneMinus());
  const limbTwilight = exp(pow(limbSun.add(0.01).div(0.085), 2).negate()).mul(sky.solarEclipse.oneMinus());

  const highAlt = smoothstep(2500, 18000, h).mul(select(sky.sphereRadius.greaterThan(1000), float(1), float(0)));
  const limbRayDens = exp(max(hMin, 0).div(-8400));
  const limbUpperDens = exp(max(hMin, 0).div(-14500));
  const limbBlue = mix(vec3(0.06, 0.24, 0.85), vec3(0.55, 0.78, 1.0), limbRayDens);
  const limbSunset = vec3(1.15, 0.34, 0.06).mul(limbTwilight).mul(limbRayDens);
  const limbSunSide = limbBlue.mul(limbUpperDens).mul(limbDay.mul(1.35)).add(limbSunset);
  // Thin translucent ~90 km emerald-green ISS airglow ribbon hovering visibly above the dark night limb!
  const airglowShell = exp(pow(hMin.sub(90000).div(15000), 2).negate()).mul(smoothstep(0.08, -0.14, limbSun));
  const limbNight = vec3(0.012, 0.055, 0.036).mul(airglowShell).mul(1.8)
    .add(vec3(0.016, 0.038, 0.085).mul(limbRayDens).mul(moonPhase).mul(smoothstep(-0.05, 0.2, dot(limbN, sky.skyMoon))));
  const limbGlow = limbSunSide.add(limbNight).mul(highAlt).mul(smoothstep(0.03, -0.015, direction.y)).mul(aboveEarth);

  return solarDome.add(moonDome).mul(atm).add(airglowGround.mul(aboveEarth)).add(limbGlow);
}

// Fast Sky-View LUT lookup matching `SkyLut.ts`'s horizon-dense signed-quadratic elevation mapping.
// Falls back to analytic `skyRadiance` when `sky.skyLut` is absent (e.g., headless unit tests).
export function sampleSkyLut(sky: SkyNodes, direction: Node<"vec3">) {
  if (!sky.skyLut) return skyRadiance(sky, direction);
  const phi = atan(direction.z, direction.x);
  const u = phi.div(TwoPi).add(0.5);
  const lat = asin(clamp(direction.y, -1, 1));
  const s = select(lat.lessThan(0), float(-1), float(1)).mul(sqrt(abs(lat).div(Math.PI * 0.5)));
  const v = clamp(s.mul(0.5).add(0.5), 0.5 / SkyLutHeight, 1 - 0.5 / SkyLutHeight);
  return texture(sky.skyLut, vec2(u, v)).level(float(0)).rgb;
}

// The scene's background: physical Rayleigh/Mie/Ozone sky, moonlit sky dome, orbital atmospheric limb,
// 8K NASA/GSFC SVS #4851 (ESA Gaia DR2, bright Hipparcos/Tycho foreground stars omitted) Milky Way rotated by S2 sidereal rotation & axial precession,
// and the refracted 0.53° Solar disc.
export function skyBackground(sky: SkyNodes, milkyWay?: Texture) {
  const direction = positionWorldDirection.normalize();
  const atm = sampleSkyLut(sky, direction);
  const dip = horizonDip(sky);
  const aboveHorizon = smoothstep(dip.sub(0.012), dip.add(0.012), direction.y);

  // Real 0.53° Solar disc (radius 0.00465 rad) with oblate horizon refraction, limb darkening, aureole & eclipse corona.
  const sunOffset = direction.sub(sky.skySun);
  const lowSun = smoothstep(0.085, 0.0, max(sky.skySun.y, 0)).mul(sky.atmosphereScale);
  const flatScale = float(1).add(lowSun.mul(0.24));
  const oblateDist = length(vec3(sunOffset.x, sunOffset.y.mul(flatScale), sunOffset.z));
  const sunRad = float(0.00465);
  const discFrac = clamp(oblateDist.div(sunRad), 0, 1);
  const sunDisc = smoothstep(sunRad.mul(1.06), sunRad.mul(0.86), oblateDist).mul(aboveHorizon);
  const limbDark = float(0.45).add(sqrt(max(float(0), float(1).sub(discFrac.mul(discFrac)))).mul(0.55));
  const sunVis = sky.solarEclipse.oneMinus();
  // Geometric Moon silhouette mask across the solar photosphere so partial eclipses carve out the overlapped
  // region while keeping the uncovered solar crescent at true photospheric radiance (DREV-030).
  const moonOffset = direction.sub(sky.skyMoon);
  const moonOblate = length(vec3(moonOffset.x, moonOffset.y.mul(flatScale), moonOffset.z));
  const moonRad = max(sky.moonState.z, 0.0001);
  const moonOcc = select(
    sky.solarEclipse.greaterThan(0.0005),
    smoothstep(moonRad.mul(0.96), moonRad.mul(1.03), moonOblate),
    float(1),
  );

  const discGain = mix(float(14.0), float(4.2), lowSun);
  const innerAureole = exp(oblateDist.div(sunRad.mul(4.5)).negate()).mul(mix(0.42, 0.85, lowSun)).mul(aboveHorizon);
  const sunsetCrimson = exp(oblateDist.div(0.11).negate()).mul(lowSun).mul(aboveHorizon).mul(0.55);

  const sunDot = dot(direction, sky.skySun);
  const totality = smoothstep(0.92, 0.995, sky.solarEclipse);
  const corona = exp(max(float(0), float(1).sub(sunDot)).mul(2200).negate()).mul(totality).mul(aboveHorizon);
  const discPart = sunDisc.mul(limbDark).mul(discGain).mul(moonOcc);
  const scatterPart = innerAureole.add(sunsetCrimson).mul(sunVis);
  const sunTerm = sky.sunDisc.mul(discPart.add(scatterPart))
    .add(vec3(0.92, 0.95, 1.0).mul(corona).mul(1.8));

  // Physical atmospheric Mie moonlight aureole & J2000 Milky Way: skip all night-only texture/transcendental work
  // during bright daytime (skyBrightness * atmosphereScale >= 0.18), saving ~1-1.5M Milky Way fetches/frame!
  const skyBrightAtm = sky.skyBrightness.mul(sky.atmosphereScale);
  const moonIllum = sky.moonState.x;
  const moonUmbra = sky.moonState.y;
  const moonNightVis = smoothstep(0.18, 0.008, skyBrightAtm.sub(0.12).max(0));
  const moonAbove = smoothstep(dip.sub(0.015), dip.add(0.03), sky.skyMoon.y);
  const hazeScale = exp(max(sky.eyeAltitude, 0).div(-1800));
  const hazeBoost = float(1).add(sky.airHaze.x.mul(2200).mul(hazeScale).mul(2.5));

  return Fn(() => {
    const out = atm.add(sunTerm).toVar();

    If(moonNightVis.mul(moonAbove).greaterThan(0.001), () => {
      const moonDist = length(direction.sub(sky.skyMoon));
      const moonHaloColor = mix(vec3(0.72, 0.82, 1.0), vec3(0.78, 0.18, 0.08), moonUmbra);
      const moonTrans = skyTransmittance(sky, sky.skyMoon);
      const moonHalo = moonHaloColor.mul(moonTrans)
        .mul(exp(moonDist.mul(-52)).mul(0.095).add(exp(moonDist.mul(-13)).mul(0.022).mul(hazeBoost)))
        .mul(pow(max(moonIllum, 0.01), 0.90))
        .mul(float(1).sub(moonUmbra.mul(0.80)))
        .mul(sky.atmosphereScale)
        .mul(moonNightVis)
        .mul(moonAbove)
        .mul(aboveHorizon);
      out.addAssign(moonHalo);
    });

    if (milkyWay) {
      If(skyBrightAtm.lessThan(0.11), () => {
        // Rotate local ENU view direction -> J2000 equatorial -> Galactic (IAU 1958 / Hipparcos J2000 rotation matrix).
        const jVec = vec3(dot(direction, sky.celestialX), dot(direction, sky.celestialY), dot(direction, sky.celestialZ));
        const gx = dot(jVec, vec3(-0.0548755604, -0.8734370902, -0.4838350155));
        const gy = dot(jVec, vec3( 0.4941094279, -0.4448296300,  0.7469822445));
        const gz = dot(jVec, vec3(-0.8676661490, -0.1980763734,  0.4559837762));
        const glon = atan(gy, gx);
        const u = fract(float(0.5).sub(glon.div(TwoPi)));
        const v = asin(clamp(gz, -1, 1)).div(Math.PI).add(0.5);

        const mwRaw = texture(milkyWay, vec2(u, v)).level(float(0)).rgb;
        // Human scotopic night vision sees the Milky Way from Earth as a delicate, lightly desaturated silver-cream
        // mist (NOT a 30-second-exposure bright orange postcard that outshines the ground 25x!); climbing above the
        // atmosphere restores full clarity, saturation & luminance smoothly.
        const spaceFrac = sky.atmosphereScale.oneMinus().clamp(0, 1);
        const mwPow = pow(max(mwRaw, vec3(0)), vec3(1.18));
        const mwLum = dot(mwPow, vec3(0.2126, 0.7152, 0.0722));
        const mwSat = mix(float(0.50), float(0.86), spaceFrac);
        const mwTint = mix(vec3(0.92, 0.96, 1.04), vec3(1.0, 1.0, 1.0), spaceFrac);
        const hazeLoad = clamp(sky.airHaze.x.mul(2200).add(sky.airHaze.z), 0, 1.2).mul(hazeScale);
        const dryClarity = float(1).sub(clamp(hazeLoad.mul(0.58), 0, 0.62));
        const mwGain = mix(float(0.054), float(0.11), spaceFrac);
        const mwGlow = max(mix(vec3(mwLum), mwPow, mwSat), vec3(0)).mul(mwTint).mul(mwGain).mul(dryClarity);
        const trans = skyTransmittance(sky, direction);

        // Full Moon Rayleigh sky-glow (`skyBrightAtm` via Daylight.moonSkyWash), local lunar glare, twilight, and
        // humid low-altitude haze suppress the Milky Way naturally (returning in lunar eclipse, mountain peaks, or space).
        const moonPhase = pow(max(moonIllum, 0), 1.35).mul(float(1).sub(moonUmbra.mul(0.95))).mul(moonAbove);
        const moonGlare = pow(max(dot(direction, sky.skyMoon), 0), 2.4).mul(moonPhase).mul(hazeBoost).mul(sky.atmosphereScale).mul(0.18);
        const hazeWash = hazeLoad.mul(0.042);
        const effectiveSkyBright = skyBrightAtm.add(moonGlare).add(hazeWash);
        const darkSky = smoothstep(0.095, 0.006, effectiveSkyBright);
        out.addAssign(mwGlow.mul(trans).mul(darkSky).mul(aboveHorizon));
      });
    }

    return out;
  })();
}
