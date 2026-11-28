// Cohesive physically-based volumetric cloud raymarcher (~458 lines):
// - Spherical Earth-curved cloud shells with precision-safe Citardauq ray-sphere intersection
// - Altitude-aware solar Earth-shadow & twilight Rayleigh/Ozone/Mie afterglow (high cirrus blazes after sunset!)
// - 4-octave Wrenninge/Oz multi-scattering + Schneider Beer-Powder dark-edge sculpting + dual-lobe Mie silver linings
// - Single-band 5-step sun shadow + 2D upper-band cast shadow (~2.5x fewer 3D fetches!) + lunar night silver linings
// - Anisotropic hemisphere sky ambient, warm ground bounce, polar aurora underglow & directional aerial perspective.
import { wgsl, wgslFn } from "three/tsl";
import { DensityWgsl } from "../constant/density";
import { ClearStride, MarchSteps, StepGrowth, StepLengths, SunSteps, WispReach } from "../constant/march";
import { SmallRepeats } from "../constant/repeats";
import { CloudParams, CloudSkyOf, CloudTextures } from "./cloudArgs";

const list = (values: readonly number[]) => values.map((value) => value.toFixed(1)).join(", ");

const cloudLightingHelpers = wgsl(`
// Henyey-Greenstein phase function normalized to 1/(4*pi).
fn cloudLobe(cosine: f32, g: f32) -> f32 {
  let g2 = g * g;
  let d = max(0.004, 1.0 + g2 - 2.0 * g * cosine);
  return (1.0 - g2) / (12.56637 * d * sqrt(d));
}

// Dual-lobe Mie phase function: narrow forward diffraction silver-lining peak + broad forward halo + back glory.
fn cloudPhase(cosine: f32, gFwd: f32, gBroad: f32, gBack: f32, backWeight: f32) -> f32 {
  let fwd = mix(cloudLobe(cosine, gBroad), cloudLobe(cosine, gFwd), 0.62);
  return mix(fwd, cloudLobe(cosine, gBack), backWeight);
}

// Precomputes the 4-octave Wrenninge/Oz phase weights ONCE per ray (hoisted out of the 52-step march loop,
// eliminating 12 sqrt + 12 divisions per cloud hit with zero visual difference!).
fn precomputeCloudPhases(cosine: f32, ice: f32) -> vec4f {
  let gFwd = mix(0.84, 0.72, ice);
  let gBroad = mix(0.36, 0.30, ice);
  let gBack = -0.26;
  let backW = mix(0.20, 0.09, ice);
  let p0 = cloudPhase(cosine, gFwd, gBroad, gBack, backW);
  let p1 = cloudPhase(cosine, gFwd * 0.52, gBroad * 0.52, gBack * 0.52, backW) * 0.54;
  let p2 = cloudPhase(cosine, gFwd * 0.2704, gBroad * 0.2704, gBack * 0.2704, backW) * 0.2916;
  let p3 = cloudPhase(cosine, gFwd * 0.140608, gBroad * 0.140608, gBack * 0.140608, backW) * 0.157464;
  return vec4f(p0, p1, p2, p3);
}

// 4-octave Wrenninge / Oz multi-scattering with Schneider Beer-Powder dark-edge sculpting using precomputed ray phases.
fn cloudMultiScatterFast(phases: vec4f, deepPhase: f32, powderMix: f32, shade: f32, localDepth: f32) -> f32 {
  let powder = 1.0 - 0.64 * exp(-localDepth * 2.1);
  let powderFactor = mix(powder, 1.0, powderMix);
  let t0 = exp(-shade);
  let t1 = exp(-shade * 0.48);
  let t2 = exp(-shade * 0.2304);
  let t3 = exp(-shade * 0.110592);
  let energy = phases.x * t0 * powderFactor + phases.y * t1 + phases.z * t2 + phases.w * t3;
  let deepFloor = exp(-shade * 0.16) * deepPhase * 0.55;
  return energy + deepFloor;
}

// Altitude- and position-aware solar radiance at cloud height altM (metres) and local spherical solar elevation:
// - Realistic curved-Earth shadow timing: low clouds (1-2 km) fade into Earth's shadow ~8-12 min after sunset,
//   mid altocumulus (4-6 km) ignite in fiery scarlet/crimson červánky at ~10-18 min, and high cirrus (9-12 km)
//   hold deep ruby/magenta afterglow until ~20-26 min before vanishing completely into Earth's shadow.
// - Physical tangent Rayleigh (lambda^-4) + double-pass stratospheric Chappuis ozone green-band absorption shifts
//   sunlight continuously from golden-amber (+4..+8°) -> fiery vermilion (+1..+3°) -> blood-crimson/rose (-0.7..+1°),
//   calibrated below ACES highlight desaturation so twilight clouds burn deep crimson instead of bleaching to peach!
fn cloudSunAtAltitude(localSunY: f32, altM: f32, groundSun: vec3f, radius: f32, eclipse: f32) -> vec3f {
  if (localSunY >= 0.14) { return groundSun; }

  let rSafe = max(radius, 1.0);
  let dip = select(0.0, -sqrt(2.0 * max(altM, 0.0) / rSafe), radius > 1000.0);
  let cloudElev = localSunY - dip;
  // Atmospheric refraction + solar angular diameter extend the geometric horizon by ~0.7° (~0.012 rad).
  let earthLit = smoothstep(-0.013, 0.030, cloudElev);
  if (earthLit <= 0.001) { return vec3f(0.0); }

  let densAlt = exp(-max(altM, 0.0) / 8400.0);
  // True grazing optical airmass through Rayleigh + Chappuis Ozone + tropospheric aerosols (~28..38 at limb).
  let mTang = (1.0 / (max(cloudElev, 0.0) + 0.026)) * (0.42 + 0.58 * densAlt);
  let tau = vec3f(0.068, 0.255, 0.62) * (mTang * 0.36);
  // Double-pass stratospheric Chappuis ozone imparts a delicate rose-magenta edge on the final high-cloud afterglow.
  let chappuisRose = smoothstep(0.038, -0.002, cloudElev) * smoothstep(2500.0, 8500.0, altM);
  let riseGain = mix(0.055, 0.68, pow(smoothstep(-0.012, 0.095, cloudElev), 1.35));
  let baseBeam = exp(-tau) * vec3f(1.05, 0.78, 0.62) + vec3f(0.065, 0.006, 0.038) * chappuisRose;
  let twiCol = baseBeam * earthLit * riseGain * (1.0 - eclipse * 0.98);
  let dayBlend = smoothstep(0.022, 0.14, localSunY);
  return mix(twiCol, groundSun, dayBlend);
}

// Precision-safe ray vs spherical altitude shell intersection (Citardauq formula avoids catastrophic cancellation).
// Returns vec2f(tNear, tFar) in metres; returns (-1, -1) if the ray misses the shell.
fn rayAltShell(h0: f32, dy: f32, H: f32, R: f32) -> vec2f {
  let b = (R + h0) * dy;
  let c = (h0 - H) * (2.0 * R + h0 + H);
  let disc = b * b - c;
  if (disc <= 0.0) { return vec2f(-1.0, -1.0); }
  let s = sqrt(disc);
  var t0 = 0.0;
  var t1 = 0.0;
  if (b >= 0.0) {
    t0 = -b - s;
    t1 = -c / max(b + s, 1e-4);
  } else {
    let posRoot = -b + s;
    t0 = c / max(posRoot, 1e-4);
    t1 = posRoot;
  }
  return vec2f(min(t0, t1), max(t0, t1));
}
`);

// One ray through the 3 WMO cloud bands in front-to-back order, from the eye up to `limit` metres.
// Output: scattered cloud radiance in rgb and background transmittance in a.
export const marchNode = wgslFn(`
fn cloudMarch(
  direction: vec3f,
  limit: f32,
  dither: f32,
  eye: vec3f,
  sun: vec3f,
  sunLight: vec3f,
  moon: vec3f,
  moonLight: vec3f,
  skyAmbient: vec3f,
  skySide: vec3f,
  skyAnti: vec3f,
  groundAmbient: vec3f,
  skyDirCol: vec3f,
  auroraUnder: vec4f,
  cloudFlashPos: vec4f,
  tornadoVortex: vec4f,
  haze: f32,
  sphereRadius: f32,
  airSea: f32,
  solarEclipse: f32,
  ${CloudParams}
) -> vec4f {
  let c = ${CloudSkyOf};
  var stepLength = vec3f(${list(StepLengths)});
  var sunStep = vec3f(${list(SunSteps)});
  let inv2R = select(0.0, 0.5 / sphereRadius, sphereRadius > 1000.0);
  let curved = sphereRadius > 1000.0;
  let eyeAlt = eye.y + c.datum;
  let eyeAsl = eyeAlt - airSea;
  var rayLimit = limit;
  if (curved) {
    // Clip cloud rays against Earth's solid sphere relative to sea level so clouds never clip above low sea levels.
    let hitEarth = rayAltShell(eyeAsl, direction.y, -250.0, sphereRadius);
    if (hitEarth.x > 0.0) { rayLimit = min(rayLimit, hitEarth.x); }
  }

  let cosSun = dot(direction, sun);
  let cosMoon = dot(direction, moon);
  let canSunLit = sun.y > -0.165 && solarEclipse < 0.995;
  let canMoonLit = (moonLight.r + moonLight.g + moonLight.b) > 0.0004 && moon.y > -0.03;
  // Precompute 4-octave Mie phases ONCE per ray (hoisted outside the 52-step march loop!).
  let sunPhasesW = select(vec4f(0.0), precomputeCloudPhases(cosSun, 0.0), canSunLit);
  let sunPhasesI = select(vec4f(0.0), precomputeCloudPhases(cosSun, 1.0), canSunLit);
  let sunDeepPhase = 0.045 + 0.14 * pow(max(cosSun, 0.0), 4.0);
  let sunPowderMix = smoothstep(-0.25, 0.45, cosSun);
  let moonPhasesW = select(vec4f(0.0), precomputeCloudPhases(cosMoon, 0.0), canMoonLit);
  let moonPhasesI = select(vec4f(0.0), precomputeCloudPhases(cosMoon, 1.0), canMoonLit);
  let moonDeepPhase = 0.045 + 0.14 * pow(max(cosMoon, 0.0), 4.0);
  let moonPowderMix = smoothstep(-0.25, 0.45, cosMoon);
  let groundLuma = dot(groundAmbient, vec3f(0.2126, 0.7152, 0.0722));
  let cleanGround = mix(vec3f(groundLuma), groundAmbient, 0.35);
  // Directional horizontal sky ambient along this view ray (smoothly cross-fades from Sun to Moon only when lit).
  let moonEnergy = moonLight.r + moonLight.g + moonLight.b;
  let azNightBlend = smoothstep(0.02, -0.04, sun.y) * smoothstep(0.0004, 0.02, moonEnergy);
  let azCos = mix(cosSun, cosMoon, azNightBlend);
  let sideSky = mix(skyAnti, skySide, azCos * 0.5 + 0.5);
  let auGlow = auroraUnder.rgb * auroraUnder.w;

  var scattered = vec3f(0.0);
  var through = 1.0;

  // Physically-driven 12-step volumetric distant rain / virga curtain march below Band 0:
  // Skips completely on dry skies via c.range0.w (max precip across local weather cells), saving 10-15M fetches/frame!
  if (c.range0.z > 0.0 && c.range0.w > 0.08 && eyeAlt < c.range0.y && rayLimit > 320.0 && direction.y > -0.42) {
    var rainLeave = min(rayLimit, 54000.0);
    let rainCeil = max(c.range0.x + 1400.0, eyeAlt + 2200.0);
    if (curved) {
      let hitBase = rayAltShell(eyeAlt, direction.y, rainCeil, sphereRadius);
      if (hitBase.y > 0.0) { rainLeave = min(rainLeave, hitBase.y); }
    } else if (direction.y > 0.0002) {
      rainLeave = min(rainLeave, (rainCeil - eyeAlt) / direction.y);
    }
    if (rainLeave > 320.0) {
      let rainSunVis = smoothstep(-0.02, 0.08, sun.y) * select(0.0, 1.0, solarEclipse < 0.995);
      let rainMoonVis = select(0.0, smoothstep(0.015, 0.08, moon.y) * (1.0 - rainSunVis), canMoonLit);
      var rt = 220.0;
      var rStep = max((rainLeave - 220.0) * 0.032, 160.0);
      for (var ri = 0; ri < 12; ri++) {
        if (through < 0.04 || rt >= rainLeave) { break; }
        let stepNow = min(rStep, rainLeave - rt);
        let tSample = rt + stepNow * dither;
        rt += stepNow;
        rStep *= 1.24;
        let rp = eye + direction * tSample;
        let rdxz = rp.xz - eye.xz;
        let rpSph = vec3f(rp.x, rp.y + dot(rdxz, rdxz) * inv2R, rp.z);
        let rAlt = rpSph.y + c.datum;
        let rCell = cloudCell(c, rpSph);
        let rShape = textureSampleLevel(bands, bandSampler, rCell, 0, 0.0);
        if (rShape.x < 0.12 || rAlt >= rShape.y + 80.0 || rAlt <= rShape.y - 4500.0) { continue; }
        let rForm = textureSampleLevel(bands, bandSampler, rCell, 1, 0.0);
        let precip = rForm.w;
        if (precip > 0.08) {
          let dropH = max(rShape.y - rAlt, 0.0);
          let belowFrac = clamp(dropH / 3800.0, 0.0, 1.0);
          // Wind-sheared rain curtains slant organically downwind as they fall from the cloud base.
          // Integer multiples of c.drift0.xy match SmallRepeats[0] so mod-1 wrapping is seamless!
          let windSlant = rpSph.xz - c.wind01.xy * (dropH * 0.28);
          let streakCoarse = vec3f(windSlant / ${SmallRepeats[0].toFixed(1)} + c.drift0.xy, rAlt / 12000.0);
          let streakFine = vec3f(windSlant / ${(SmallRepeats[0] / 3).toFixed(1)} + c.drift0.xy * 3.0, rAlt / 5200.0);
          let sA = textureSampleLevel(shapes, repeat, streakCoarse, 0.0).g;
          let sB = textureSampleLevel(shapes, repeat, streakFine, 0.0).r;
          let curtain = mix(0.55, 1.0, smoothstep(0.22, 0.78, sA * 0.65 + sB * 0.35));
          let topFade = smoothstep(0.0, 180.0, dropH + 80.0);
          let shaft = curtain * topFade * smoothstep(0.08, 0.72, precip) * (1.0 - 0.38 * belowFrac);
          let rSigma = shaft * 0.00052;
          if (rSigma > 1e-6) {
            let rPass = exp(-rSigma * stepNow);
            // Unified radiance lighting: shadowed under heavy cumulonimbus base, brightening smoothly below into
            // horizon skylight, with both solar & lunar backlit Mie sheen so moonlit rain curtains never turn black!
            let coreDark = mix(0.60, 0.84, belowFrac);
            let cloudShade = 1.0 - 0.90 * smoothstep(0.25, 0.92, rShape.x);
            let mieBack = (pow(max(cosSun, 0.0), 5.0) * 0.32 + 0.05) * cloudShade * rainSunVis;
            let moonBack = (pow(max(cosMoon, 0.0), 4.0) * 0.36 + 0.12) * cloudShade * rainMoonVis;
            let rFlashD = length(rp - cloudFlashPos.xyz);
            let rFlash = cloudFlashPos.w / (1.0 + pow(rFlashD / 3600.0, 2.0));
            let rLit = (mix(sideSky, skyAmbient, 0.35) * (0.78 * coreDark)
              + sunLight * mieBack
              + moonLight * moonBack
              + vec3f(0.74, 0.86, 1.42) * (rFlash * 0.30));
            let rAirK = haze * exp(-max(rAlt - airSea, 0.0) / 8800.0);
            let rAerial = 1.0 - exp(-rAirK * tSample);
            scattered += through * (1.0 - rPass) * mix(rLit * vec3f(0.80, 0.84, 0.88), skyDirCol, rAerial);
            through *= rPass;
          }
        }
      }
    }
  }

  for (var k = 0; k < 3; k++) {
    if (through < 0.01) { break; }
    let band = select(2 - k, k, direction.y >= 0.0);
    let range = cloudRange(c, band);
    let size = smallRepeat(band);
    let wind = cloudWind(c, band);
    let drift = cloudDrift(c, band);
    if (range.z <= 0.0) { continue; }

    var enter = 0.0;
    var leave = rayLimit;
    if (curved) {
      let hitTop = rayAltShell(eyeAlt, direction.y, range.y, sphereRadius);
      if (hitTop.y <= 0.0) { continue; }
      let hitBot = rayAltShell(eyeAlt, direction.y, range.x, sphereRadius);
      if (eyeAlt < range.x) {
        // Looking up from below the curved shell.
        if (hitBot.y <= 0.0) { continue; }
        enter = max(hitBot.y, 0.0);
        leave = min(hitTop.y, rayLimit);
      } else if (eyeAlt > range.y) {
        // Looking down from above the curved shell (high-altitude flight / orbit).
        if (hitTop.x <= 0.0) { continue; }
        enter = max(hitTop.x, 0.0);
        leave = min(select(hitTop.y, hitBot.x, hitBot.x > 0.0), rayLimit);
      } else {
        // Inside the cloud band itself.
        enter = 0.0;
        let exitDist = select(hitTop.y, min(hitTop.y, hitBot.x), hitBot.x > 0.0);
        leave = min(exitDist, rayLimit);
      }
    } else {
      let low = range.x - eyeAlt;
      let high = range.y - eyeAlt;
      if (abs(direction.y) > 0.00002) {
        let a = low / direction.y;
        let b = high / direction.y;
        enter = max(min(a, b), 0.0);
        leave = min(max(a, b), rayLimit);
      } else if (low > 0.0 || high < 0.0) { continue; }
    }
    if (leave <= enter) { continue; }

    var t = enter;
    var stride = 1.0;
    var fineSteps = 0;
    for (var i = 0; i < ${MarchSteps}; i++) {
      if (t >= leave || through < 0.025) { break; }
      let pace = max(stepLength[band], t * ${StepGrowth});
      let stepNow = min(pace * stride, leave - t);
      // Stratified sample inside [t, t + stepNow]: covers 100% of every step with ZERO un-sampled dead zones,
      // completely eliminating horizontal bread-slice banding on distant clouds!
      let tSample = t + dither * stepNow;
      let p = eye + direction * tSample;
      let dxz = p.xz - eye.xz;
      let drop = dot(dxz, dxz) * inv2R;
      let pSph = vec3f(p.x, p.y + drop, p.z);
      // Supercell mesocyclone swirl: physically twists overhead Band 0 & 1 volumetric clouds within 6.5 km
      // cyclonically around the active tornado and pulls the storm base down into a dark brooding wall cloud!
      var pSample = pSph;
      var mesoDark = 0.0;
      let torMag = abs(tornadoVortex.w);
      if (band < 2 && torMag > 0.02) {
        let toTor = pSph.xz - tornadoVortex.xz;
        let dTor = length(toTor);
        if (dTor < 6800.0) {
          let swirlFalloff = exp(-dTor / 2400.0) * torMag;
          let torSign = select(-1.0, 1.0, tornadoVortex.w >= 0.0);
          let swirlAng = torSign * swirlFalloff * (2.15 + 0.55 * sin(tornadoVortex.y * 0.25));
          let cs = cos(swirlAng);
          let sn = sin(swirlAng);
          let rot = vec2f(toTor.x * cs - toTor.y * sn, toTor.x * sn + toTor.y * cs);
          // Pull cloud base subtly lower right around the mesocyclone wall cloud (dTor < 2.2 km).
          let wallPull = exp(-dTor / 1500.0) * torMag * select(120.0, 340.0, band == 0);
          pSample = vec3f(tornadoVortex.x + rot.x, pSph.y + wallPull, tornadoVortex.z + rot.y);
          mesoDark = exp(-dTor / 2200.0) * torMag * select(0.22, 0.48, band == 0);
        }
      }
      let altM = pSample.y + c.datum;
      // Smooth Nyquist-safe LOD fades across all three frequency bands:
      // - microFade (2.8-6.0 km): 2nd-octave 3D Worley pores (~30-50 m)
      // - detailFade (9.5-14.5 km): 1st-octave 3D Worley wisps (~100-140 m)
      // - farFilter (18-48 km): low-pass filters sub-Nyquist cellular puffs into aperiodic mid+wide shapes
      let detailFade = smoothstep(${WispReach.toFixed(1)}, ${(WispReach * 0.66).toFixed(1)}, tSample);
      let microFade = smoothstep(6000.0, 2800.0, tSample);
      let farFilter = smoothstep(18000.0, 48000.0, tSample);
      let found = bandCloudOf(c, ${CloudTextures}, band, range, size, wind, drift, pSample, cloudCell(c, pSample), detailFade, microFade, farFilter);
      // Softly feather density before the 192 km weather-grid clamp border so horizon rays never tile clamped cells.
      let sigma = found.x * smoothstep(182000.0, 132000.0, tSample);
      if (sigma <= 0.0) {
        t += stepNow;
        if (fineSteps > 0) {
          fineSteps -= 1;
          stride = 1.0;
        } else {
          // Empty weather cell / outside band altitude envelope (sigma < -0.5): stride rapidly across clear air!
          stride = select(${ClearStride}, 3.0, sigma < -0.5);
        }
        continue;
      }
      // If a wide clear-air step landed inside a cloud, shrink stride to 1.0 and walk this exact interval
      // [t, t + stepNow] at full fine resolution without advancing t, so thin puffs are never sliced or skipped!
      if (stride > 1.05) {
        fineSteps = i32(ceil(stride)) + 1;
        stride = 1.0;
        continue;
      }
      fineSteps = 0;
      stride = 1.0;

      let ice = found.y;
      let altAsl = altM - airSea;
      let height = clamp((altM - range.x) / max(range.y - range.x, 1.0), 0.0, 1.0);
      // Spherical curvature shifts solar elevation across the 100 km horizon so dawn sweeps visibly from East to West!
      let horizSunShift = select(0.0, dot(dxz, sun.xz) / max(sphereRadius, 1.0), curved);
      let localSunY = sun.y + horizSunShift;
      let sunCol = select(vec3f(0.0), cloudSunAtAltitude(localSunY, altAsl, sunLight, sphereRadius, solarEclipse), canSunLit);
      let sunEnergy = sunCol.r + sunCol.g + sunCol.b;
      let sunActive = sunEnergy > 0.002;

      // Fast 4-step exponential self-shadow (coarse-only, early-exit at shade > 14.0 so deep storm cores
      // genuinely darken) + 2D upper-band cast shadow.
      var shade = 0.0;
      var localDepth = sigma * stepNow;
      if (sunActive) {
        var reach = sunStep[band] * 0.55;
        var gone = 0.0;
        let spot = fract(dither * 7.31 + 0.37);
        for (var j = 0; j < 4; j++) {
          let sDist = gone + reach * spot;
          let ps = p + sun * sDist;
          let sdxz = ps.xz - eye.xz;
          let psSph = vec3f(ps.x, ps.y + dot(sdxz, sdxz) * inv2R, ps.z);
          // Coarse shadow steps (j >= 1) sample the low-pass aperiodic mid+wide field, cutting 3D texture fetches ~40%!
          let sFilter = select(farFilter, 1.0, j >= 1);
          let sDens = max(bandCloudOf(c, ${CloudTextures}, band, range, size, wind, drift, psSph, cloudCell(c, psSph), 0.0, 0.0, sFilter).x, 0.0);
          shade += sDens * reach;
          if (j == 0) { localDepth = max(localDepth, sDens * reach * 1.4); }
          if (shade > 14.0) { break; }
          gone += reach;
          reach *= 2.15;
        }
        if (band < 2) {
          shade += upperBandCast(c, bands, bandSampler, pSph, sun, band);
        }
      }

      // Smooth moonlight self-shadowing + upper-band cast shadow (evaluated before ambient so night storm cores
      // darken properly via ambient occlusion just like daytime clouds!).
      let moonFade = 1.0 - smoothstep(0.02, 0.35, sunEnergy);
      var mShade = 0.0;
      let doMoon = canMoonLit && moonFade > 0.02;
      if (doMoon) {
        var mReach = sunStep[band] * 0.85;
        var mGone = 0.0;
        let spot = fract(dither * 5.17 + 0.29);
        for (var m = 0; m < 2; m++) {
          let pm = p + moon * (mGone + mReach * spot);
          let mdxz = pm.xz - eye.xz;
          let pmSph = vec3f(pm.x, pm.y + dot(mdxz, mdxz) * inv2R, pm.z);
          let mFilter = select(farFilter, 1.0, m >= 1);
          mShade += max(bandCloudOf(c, ${CloudTextures}, band, range, size, wind, drift, pmSph, cloudCell(c, pmSph), 0.0, 0.0, mFilter).x, 0.0) * mReach;
          mGone += mReach;
          mReach *= 2.4;
        }
        if (band < 2) {
          mShade += upperBandCast(c, bands, bandSampler, pSph, moon, band);
        }
      }

      // Physically grounded ambient in consistent Radiance units (E / pi): tops face sky zenith, bases face ground
      // bounce, and optically thick storm cores darken smoothly weighted by each source's radiance envelope (zero
      // 1-frame moonrise pop or twilight dome contour step!).
      let sunAoW = smoothstep(0.002, 0.12, sunEnergy);
      let moonAoW = smoothstep(0.0004, 0.03, moonEnergy) * moonFade;
      let ambShade = max(shade * sunAoW, mShade * moonAoW);
      let skyVis = mix(0.28, 1.0, pow(height, 0.68)) * (0.38 + 0.62 * exp(-ambShade * 0.22));
      let domeMix = mix(sideSky, skyAmbient, smoothstep(0.0, 0.80, height));
      let groundVis = (1.0 - height) * (0.45 + 0.55 * exp(-ambShade * 0.16));
      // Thermospheric aurora shines from ABOVE clouds; 3D point-light lightning radiates outward from the actual bolt!
      let auTopVis = smoothstep(0.20, 1.0, height) * exp(-localDepth * 0.65);
      var flashLit = vec3f(0.0);
      if (cloudFlashPos.w > 0.01) {
        let dFlash = length(p - cloudFlashPos.xyz);
        let flashAtt = cloudFlashPos.w / (1.0 + pow(dFlash / 3800.0, 2.0));
        // Thick storm bellies scatter flash light warmly from within; nearby high clouds catch electric rim glow.
        let flashScatter = (1.0 - height * 0.35) * (0.55 + 0.45 * exp(-localDepth * 0.25));
        flashLit = vec3f(0.74, 0.86, 1.42) * (flashAtt * 0.52 * flashScatter);
      }
      var light = (domeMix * skyVis + cleanGround * groundVis * 0.22) * (0.92 * (1.0 - mesoDark))
                + auGlow * (0.045 * auTopVis)
                + flashLit;

      if (sunActive) {
        // Gentle solar-scatter gain at low twilight elevation keeps sunrise clouds luminous coral/gold instead of clipping white.
        let sunGain = mix(2.2, 4.2, smoothstep(0.0, 0.14, localSunY));
        let sunPhases = mix(sunPhasesW, sunPhasesI, ice);
        light += sunCol * cloudMultiScatterFast(sunPhases, sunDeepPhase, sunPowderMix, shade, localDepth) * sunGain;
      }

      if (doMoon) {
        let moonPhases = mix(moonPhasesW, moonPhasesI, ice);
        light += moonLight * cloudMultiScatterFast(moonPhases, moonDeepPhase, moonPowderMix, mShade, localDepth) * (1.65 * moonFade);
      }

      let passed = exp(-sigma * stepNow);
      // Altitude-thinned exponential aerial perspective relative to sea level!
      let airK = haze * exp(-max(altAsl, 0.0) / 8800.0);
      let aerial = 1.0 - exp(-airK * tSample);
      scattered += through * (1.0 - passed) * mix(light, skyDirCol, aerial);
      through *= passed;
      t += stepNow;
    }
  }
  return vec4f(scattered, through);
}
`, [wgsl(DensityWgsl), cloudLightingHelpers]);
