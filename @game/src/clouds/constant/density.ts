// Cohesive shared WGSL cloud density reconstruction, manual float32 band filtering & wall-cloud deformation (~286 lines).
import { BroadRepeat, DetailRepeat, SmallRepeats, StreakStretch } from "./repeats";

// Shares of the sky the cover levels are tabulated for (noiseVolumes).
export const CoverSteps = 32;

// What the density function reads besides its textures, as the fields of the WGSL struct CloudSky; every function
// that builds one takes them as parameters of the same names (fn/cloudArgs).
//   grid    xy: place of the render origin on the weather grid in planet repeats, z: 1 / planet span, w: cells a side
//   steer   place of the render origin in the broad shapes, in repeats
//   datum   world height of render-space y = 0
//   range#  per band: lowest base and highest top near the eye, and z above zero when the band holds cloud there
//   drift#  per band, in repeats of its small shapes with the wind's drift taken off: xy plain, zw streaked
//   wind01  unit direction of the wind of band 0 in xy and of band 1 in zw; wind2 that of band 2
export const CloudSkyFields = [
  ["grid", "vec4f"], ["steer", "vec2f"], ["datum", "f32"], ["range0", "vec4f"], ["range1", "vec4f"], ["range2", "vec4f"],
  ["drift0", "vec4f"], ["drift1", "vec4f"], ["drift2", "vec4f"], ["wind01", "vec4f"], ["wind2", "vec2f"],
] as const;

const CloudSkyStruct = `struct CloudSky { ${CloudSkyFields.map(([name, type]) => `${name}: ${type}`).join(", ")} }`;

const literal = (value: number) => value.toFixed(1);

// Cloud water at a point, reconstructed from the simulated bands, in WGSL. The bands say where cloud is, how much
// of the sky it covers, how high it reaches, how thick it is optically, how icy, and what form it has; noise only
// places the elements a weather cell is too coarse to hold, at exactly the simulated cover. Positions are render
// space. The textures are function arguments, because WGSL binds them where three.js declares them:
//   bands   per band two layers, [cover, base, top, extinction per metre] and [ice, billow, breadth, streak]
//   shapes  heaped, smooth and cellular noise; details fine noise for wisps; both share `repeat`, a repeating
//           linear sampler
//   levels  for each cover step, the noise level above which that share of a layer lies, per character, read
//           through `repeat` at texel centres, so it filters between steps and never wraps
export const DensityWgsl = `
${CloudSkyStruct}

fn cloudRange(c: CloudSky, band: i32) -> vec4f {
  switch band { case 0: { return c.range0; } case 1: { return c.range1; } default: { return c.range2; } }
}

fn cloudDrift(c: CloudSky, band: i32) -> vec4f {
  switch band { case 0: { return c.drift0; } case 1: { return c.drift1; } default: { return c.drift2; } }
}

fn cloudWind(c: CloudSky, band: i32) -> vec2f {
  switch band { case 0: { return c.wind01.xy; } case 1: { return c.wind01.zw; } default: { return c.wind2; } }
}

fn smallRepeat(band: i32) -> f32 {
  switch band { case 0: { return ${literal(SmallRepeats[0])}; } case 1: { return ${literal(SmallRepeats[1])}; } default: { return ${literal(SmallRepeats[2])}; } }
}

// Weather cell coordinates of a render-space point, eased and clamped so far-horizon rays never wrap behind the eye.
fn cloudCell(c: CloudSky, p: vec3f) -> vec2f {
  let uv = clamp(p.xz * c.grid.z + c.grid.xy, vec2f(0.0), vec2f(1.0));
  let at = uv * c.grid.w - 0.5;
  let part = fract(at);
  let halfTex = 0.5 / c.grid.w;
  return clamp((floor(at) + part * part * (3.0 - 2.0 * part) + 0.5) / c.grid.w, vec2f(halfTex), vec2f(1.0 - halfTex));
}

// Smooth, cellular or heaped character, by how billowed the cloud is.
fn cloudForm(characters: vec3f, billow: f32) -> f32 {
  if (billow < 0.55) { return mix(characters.g, characters.b, billow / 0.55); }
  return mix(characters.b, characters.r, (billow - 0.55) / 0.45);
}

// The levels between two tabulated covers, filtered by the sampler: texel i is centred at (i + 0.5) / texels.
fn coverLevels(levels: texture_2d<f32>, filtered: sampler, cover: f32) -> vec3f {
  let at = (clamp(cover, 0.0, 1.0) * ${literal(CoverSteps)} + 0.5) / ${literal(CoverSteps + 1)};
  return textureSampleLevel(levels, filtered, vec2f(at, 0.5), 0.0).rgb;
}

// Manual bilinear filter on rgba32float band array via textureLoad so devices without optional
// float32-filterable compile cleanly while keeping 32-bit float altitude precision (DREV-025).
fn sampleBands(bands: texture_2d_array<f32>, uv: vec2f, layer: i32) -> vec4f {
  let dims = vec2i(textureDimensions(bands));
  let maxIdx = max(dims - vec2i(1), vec2i(0));
  let f = clamp(uv, vec2f(0.0), vec2f(1.0)) * vec2f(dims) - vec2f(0.5);
  let i0 = vec2i(floor(f));
  let t = clamp(f - vec2f(i0), vec2f(0.0), vec2f(1.0));
  let c0 = clamp(i0, vec2i(0), maxIdx);
  let c1 = clamp(i0 + vec2i(1), vec2i(0), maxIdx);
  let a = textureLoad(bands, vec2i(c0.x, c0.y), layer, 0);
  let b = textureLoad(bands, vec2i(c1.x, c0.y), layer, 0);
  let c = textureLoad(bands, vec2i(c0.x, c1.y), layer, 0);
  let d = textureLoad(bands, vec2i(c1.x, c1.y), layer, 0);
  return mix(mix(a, b, t.x), mix(c, d, t.x), t.y);
}

// Extinction per metre of one band at a render-space point in x, its ice share in y.
// detailFade (0..1) smoothly fades 1st-octave 3D Worley wisps; microFade (0..1) smoothly fades 2nd-octave
// fine pores within Nyquist range (< 8.5 km); farFilter (0..1) low-pass filters sub-Nyquist small puffs
// into broad shapes on the far horizon (24-58 km), eliminating distant moire flicker while saving 3D fetches.
fn bandCloud(c: CloudSky, bands: texture_2d_array<f32>, shapes: texture_3d<f32>, details: texture_3d<f32>,
    repeat: sampler, levels: texture_2d<f32>, band: i32, p: vec3f, cell: vec2f, fine: bool) -> vec2f {
  let w = select(0.0, 1.0, fine);
  let res = bandCloudOf(c, bands, shapes, details, repeat, levels, band, cloudRange(c, band), smallRepeat(band),
    cloudWind(c, band), cloudDrift(c, band), p, cell, w, w, 0.0);
  return vec2f(max(res.x, 0.0), res.y);
}

// bandCloud with the band's range, small repeat, wind and drift given, for a caller that holds them for many points.
// Returns x = -1.0 sentinel when the cell/altitude holds zero cloud so raymarchers can stride empty air rapidly.
fn bandCloudOf(c: CloudSky, bands: texture_2d_array<f32>, shapes: texture_3d<f32>, details: texture_3d<f32>,
    repeat: sampler, levels: texture_2d<f32>, band: i32, range: vec4f, size: f32, wind: vec2f, drift: vec4f, p: vec3f, cell: vec2f,
    detailFade: f32, microFade: f32, farFilter: f32) -> vec2f {
  let y = p.y + c.datum;
  if (range.z <= 0.0 || y <= range.x || y >= range.y) { return vec2f(-1.0, 0.0); }
  let shape = sampleBands(bands, cell, band * 2);
  if (shape.x < 0.01) { return vec2f(-1.0, 0.0); }
  let h = (y - shape.y) / (shape.z - shape.y);
  if (h <= 0.0 || h >= 1.0) { return vec2f(0.0); }
  let form = sampleBands(bands, cell, band * 2 + 1);
  let ice = form.x;
  let billow = form.y;
  let breadth = form.z;
  // Band 0 packs normalized precipitation in form.w for rain/virga shafts; streaks apply only to Band 1 & 2.
  let streak = select(form.w, 0.0, band == 0);
  let tower = billow * breadth;
  // Anvil (Band 2 Cumulonimbus) gets natural upper-wind fibrous shearing for feathery overhanging plumes.
  let effStreak = select(streak, max(streak, tower * 0.56 * smoothstep(0.15, 0.85, h)), band == 2);

  let across = vec2f(-wind.y, wind.x);
  // For Cumulonimbus towers (tower > 0.35), unify Band 0 & 1 small-scale coordinates with Band 0 so the
  // vertical turret is ONE unbroken 3D cauliflower column with zero horizontal seams between bands!
  let towerLock = select(smoothstep(0.35, 0.78, tower), 0.0, band == 2);
  let effSize = mix(size, ${literal(SmallRepeats[0])}, towerLock);
  let effDrift = mix(drift, c.drift0, towerLock);
  let plain = p.xz / effSize + effDrift.xy;
  let alongCoord = dot(p.xz, wind) / (effSize * ${literal(StreakStretch)});
  let acrossCoord = dot(p.xz, across) / effSize;
  // Physical vertical wind shear (fallstreaks): falling ice crystals trail gently behind the faster upper head.
  let shearAlong = (h - 0.5) * 0.20 * effStreak;
  let drawn = vec2f(alongCoord + shearAlong, acrossCoord) + effDrift.zw;
  // Natural 3D cauliflower proportions (0.76 vertical scale avoids tall streaky vertical barcode walls!).
  let upright = mix(1.0, 0.76, billow);
  let broad = vec3f(p.x / ${literal(BroadRepeat)} + c.steer.x, y / ${literal(BroadRepeat)} * upright, p.z / ${literal(BroadRepeat)} + c.steer.y);
  let wide = textureSampleLevel(shapes, repeat, broad, 0.0).rgb;
  // Integer-matrix rotated mid-scale sample (31.0 deg, sqrt(34) scale -> ~20.6 km) domain-warped by wide (120 km
  // non-repeating across the entire visible horizon!) so the distant sky never tiles into perspective rows!
  let midWarp = (wide.rg - 0.5) * 0.92;
  let midCoord = vec3f(broad.x * 5.0 - broad.z * 3.0 + 0.17 + midWarp.x, broad.y * 5.8 + 0.31, broad.x * 3.0 + broad.z * 5.0 + 0.53 + midWarp.y);
  let mid = textureSampleLevel(shapes, repeat, midCoord, 0.0).rgb;
  // Multi-scale domain warp bends straight repeat rows (> 1 full puff shift across wide + mid scales) while keeping
  // Jacobian distortion < 30%. Never mix(plain, drawn, effStreak) in UV space!
  let warpField = (wide.rg - 0.5) * 1.15 + (mid.rg - 0.5) * 0.65;
  let plainPos = plain + warpField;
  let drawnPos = drawn + warpField * vec2f(0.32, 0.52);
  // On the far horizon (> 18 km), low-pass filter sub-Nyquist small puffs into the warped aperiodic wide+mid field
  // (and skip the 3D narrow fetch completely past 48 km!).
  let farBase = clamp((mix(wide, mid, 0.46) - 0.5) * 1.28 + 0.5, vec3f(0.0), vec3f(1.0));
  var narrow = farBase;
  if (farFilter < 0.995) {
    let sampleY = y / effSize * upright;
    var rawNarrow = farBase;
    if (effStreak < 0.01) {
      rawNarrow = textureSampleLevel(shapes, repeat, vec3f(plainPos.x, sampleY, plainPos.y), 0.0).rgb;
    } else if (effStreak > 0.99) {
      rawNarrow = textureSampleLevel(shapes, repeat, vec3f(drawnPos.x, sampleY, drawnPos.y), 0.0).rgb;
    } else {
      // Value-space variance-preserving blend between the two clean, non-singular coordinate frames.
      let nPlain = textureSampleLevel(shapes, repeat, vec3f(plainPos.x, sampleY, plainPos.y), 0.0).rgb;
      let nDrawn = textureSampleLevel(shapes, repeat, vec3f(drawnPos.x, sampleY, drawnPos.y), 0.0).rgb;
      let sNorm = 1.0 / sqrt(effStreak * effStreak + (1.0 - effStreak) * (1.0 - effStreak));
      rawNarrow = clamp((mix(nPlain, nDrawn, effStreak) - 0.5) * sNorm + 0.5, vec3f(0.0), vec3f(1.0));
    }
    // Variance-preserving blend with warped rotated mid-scale breaks any residual repeat across perspective rows.
    let midShare = mix(0.36, 0.16, effStreak);
    let midNorm = 0.96 / sqrt(midShare * midShare + (1.0 - midShare) * (1.0 - midShare));
    let aperiodic = clamp((mix(rawNarrow, mid, midShare) - 0.5) * midNorm + 0.5, vec3f(0.0), vec3f(1.0));
    if (farFilter > 0.005) {
      let invStd = 1.0 / sqrt(farFilter * farFilter + (1.0 - farFilter) * (1.0 - farFilter));
      narrow = clamp((mix(aperiodic, farBase, farFilter) - 0.5) * mix(1.0, invStd, 0.72) + 0.5, vec3f(0.0), vec3f(1.0));
    } else {
      narrow = aperiodic;
    }
  }
  // Broad cloud keeps generous small-scale cauliflower relief so storm walls look organically billowing, never boxy!
  let characters = mix(narrow, wide * 0.78 + narrow * 0.42 - 0.10, breadth * 0.82);

  // Small elements gather and thin out organically across both 56 km and warped 15.5 km scales; the mean stays the
  // simulated cover (0.22 + 1.56 * 0.5 = 1.00) while carving realistic sky openings & irregular cloud patches!
  let fieldMod = wide.g * 0.58 + mid.g * 0.42;
  var cover = shape.x * mix(1.0, 0.22 + 1.56 * fieldMod, (1.0 - breadth * 0.72) * (1.0 - shape.x * 0.85));
  cover *= 1.0 - 0.72 * billow * (1.0 - breadth) * smoothstep(0.12, 1.0, h);
  if (band == 2) {
    // Organic wind-feathered ice anvil: tapers softly at bottom & top so it never looks like a flat floating board.
    let anvilShape = smoothstep(0.0, 0.42, h) * (1.0 - 0.55 * smoothstep(0.68, 1.0, h));
    let anvilMod = 0.48 + 0.62 * wide.g;
    cover = mix(cover, clamp(shape.x * anvilShape * anvilMod, 0.0, 0.94), tower);
  } else if (tower > 0.25) {
    // Sculpted convective turret: gently tapers & billows inward with height instead of extruding a vertical box!
    let turretTaper = select(1.0 - 0.18 * smoothstep(0.35, 1.0, h), 0.84 - 0.22 * smoothstep(0.15, 0.95, h), band == 1);
    cover = mix(cover, cover * turretTaper * (0.72 + 0.46 * wide.r), tower);
  }
  let level = cloudForm(coverLevels(levels, repeat, cover), billow);
  var body = cloudForm(characters, billow) - level;
  if (body <= -0.15) { return vec2f(0.0, ice); }
  // Smoothly distance-attenuated 3D Worley cauliflower erosion: 1st octave fades 20-28 km, 2nd octave fades
  // 4.5-8.5 km (stays strictly above Nyquist on half-res cloud rays — zero sub-pixel shimmer or LOD pop!).
  var worn = 0.5;
  if (detailFade > 0.005) {
    let curl = vec3f(wind.x, 0.0, wind.y) * (h * 0.14 * (0.35 + 0.65 * effStreak));
    // Sample isotropic world-advected Worley wisps (same wind velocity as drawnPos, zero UV-shear distortion) so
    // wind-elongated cirrus bands break up into feathery, translucent filaments instead of stiff parallel streaks.
    let dCoord = (vec3f(plainPos.x, y / effSize, plainPos.y) + curl) * (effSize / ${literal(DetailRepeat)});
    let w1 = textureSampleLevel(details, repeat, dCoord, 0.0).rgb;
    var erode = mix(1.0 - w1.r, 1.0 - w1.g, 0.35 + 0.35 * effStreak);
    if (microFade > 0.005) {
      // Pure 20° rotated 2nd octave breaks periodicity without ever blending UV frames across effStreak!
      let r2 = vec2f(dCoord.x * 0.94 - dCoord.z * 0.34, dCoord.x * 0.34 + dCoord.z * 0.94);
      let dCoord2 = vec3f(r2.x * 2.15, dCoord.y * 2.15, r2.y * 2.15) + vec3f(0.37, 0.19, 0.61);
      let w2 = textureSampleLevel(details, repeat, dCoord2, 0.0).rg;
      let erode2 = 1.0 - mix(w2.r, w2.g, 0.45);
      erode = mix(erode, erode * 0.64 + erode2 * 0.36, microFade);
    }
    worn = mix(0.5, erode, detailFade);
  }
  let crownSculpt = mix(0.75, 1.38, smoothstep(0.08, 0.82, h));
  body -= (worn - 0.5) * mix(0.14, 0.30, max(billow, effStreak)) * crownSculpt * mix(1.0, 0.58, breadth) * (1.0 - 0.40 * ice * (1.0 - effStreak));
  // Heaps have crisp sculpted cauliflower rims up close; soften edge gain smoothly with distance so tiny distant
  // puffs stay velvety instead of strobing as 1-pixel binary flecks.
  let edgeGain = mix(mix(1.5, mix(4.8, 2.1, farFilter), billow), 1.05, effStreak);
  let rawDens = clamp(body / max(1.0 - level, 0.08) * edgeGain, 0.0, 1.0);
  var density = rawDens * smoothstep(0.0, mix(0.04, 0.16, farFilter), rawDens);
  if (density <= 0.0) { return vec2f(0.0, ice); }

  // Soft vertical envelope: flat condensation base on Band 0, seamless overlap through Cumulonimbus core,
  // and feathered icy top on Band 2.
  let foot = smoothstep(0.0, mix(0.28, 0.045, billow), h);
  let crownTop = select(mix(0.68, 0.84, billow) - 0.25 * ice * breadth, 0.62, band == 2 && tower > 0.35);
  let crown = 1.0 - smoothstep(crownTop, 1.0, h);
  density *= mix(foot, smoothstep(0.0, 0.10, h), select(0.0, tower, band > 0))
           * mix(crown, 1.0 - smoothstep(0.82, 1.0, h), select(0.0, tower, band < 2));
  return vec2f(density * shape.w, ice);
}

// Fast coarse 2D upper-band shadow optical depth (zero 3D noise fetches) for multi-layer cloud casting.
fn upperBandCast(c: CloudSky, bands: texture_2d_array<f32>, p: vec3f, lightDir: vec3f,
    fromBand: i32) -> f32 {
  let ly = max(lightDir.y, 0.08);
  var castTau = 0.0;
  for (var up = fromBand + 1; up < 3; up++) {
    let r = cloudRange(c, up);
    if (r.z <= 0.0) { continue; }
    let midY = 0.5 * (r.x + r.y) - c.datum;
    let dz = midY - p.y;
    if (dz <= 0.0) { continue; }
    let hit = p + lightDir * min(dz / ly, 45000.0);
    let shape = sampleBands(bands, cloudCell(c, hit), up * 2);
    if (shape.x < 0.02) { continue; }
    let thick = max(shape.z - shape.y, 0.0);
    castTau += shape.x * shape.w * thick * 0.28 / max(ly, 0.16);
  }
  return min(castTau, 4.5);
}

// Extinction per metre of all bands together, without wisps: what light on its way through meets.
fn cloudShade(c: CloudSky, bands: texture_2d_array<f32>, shapes: texture_3d<f32>, details: texture_3d<f32>,
    repeat: sampler, levels: texture_2d<f32>, p: vec3f) -> f32 {
  let cell = cloudCell(c, p);
  return max(bandCloudOf(c, bands, shapes, details, repeat, levels, 0, c.range0, ${literal(SmallRepeats[0])}, c.wind01.xy, c.drift0, p, cell, 0.0, 0.0, 0.0).x, 0.0)
    + max(bandCloudOf(c, bands, shapes, details, repeat, levels, 1, c.range1, ${literal(SmallRepeats[1])}, c.wind01.zw, c.drift1, p, cell, 0.0, 0.0, 0.0).x, 0.0)
    + max(bandCloudOf(c, bands, shapes, details, repeat, levels, 2, c.range2, ${literal(SmallRepeats[2])}, c.wind2, c.drift2, p, cell, 0.0, 0.0, 0.0).x, 0.0);
}

// Shared supercell mesocyclone swirl & lowered wall-cloud deformation applied identically by both
// volumetric cloud raymarching and ground cloud-shadow projection (DREV-027).
// Returns vec4f(deformedPos.xyz, mesoDark).
fn deformWallCloud(pSph: vec3f, tornadoVortex: vec4f, band: i32) -> vec4f {
  let torMag = abs(tornadoVortex.w);
  if (band >= 2 || torMag <= 0.02) { return vec4f(pSph, 0.0); }
  let toTor = pSph.xz - tornadoVortex.xz;
  let dTor = length(toTor);
  if (dTor >= 6800.0) { return vec4f(pSph, 0.0); }
  let swirlFalloff = exp(-dTor / 2400.0) * torMag;
  let torSign = select(-1.0, 1.0, tornadoVortex.w >= 0.0);
  let swirlAng = torSign * swirlFalloff * (2.15 + 0.55 * sin(tornadoVortex.y * 0.25));
  let cs = cos(swirlAng);
  let sn = sin(swirlAng);
  let rot = vec2f(toTor.x * cs - toTor.y * sn, toTor.x * sn + toTor.y * cs);
  let wallPull = exp(-dTor / 1500.0) * torMag * select(120.0, 340.0, band == 0);
  let mesoDark = exp(-dTor / 2200.0) * torMag * select(0.22, 0.48, band == 0);
  return vec4f(tornadoVortex.x + rot.x, pSph.y + wallPull, tornadoVortex.z + rot.y, mesoDark);
}
`;
