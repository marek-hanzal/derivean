// Cohesive WGSL shader suite (~611 lines) for the interactive 3D planet globe map & terrain inspector:
// 1. Space background with 8K NASA/GSFC SVS #4851 (ESA Gaia DR2, bright Hipparcos/Tycho foreground stars omitted) Milky Way + atmospheric / volcanic limb glow.
// 2. Instanced real Yale BSC5 J2000 starfield (9,096 stars) + 7 Standish planets rotated to S2 epoch.
// 3. Smooth-normal relief-displaced icosahedral planet mesh with 6 analytical lenses (Natural, Sub-Sea/Elev,
//    Slope/Mountains, Holes/Ridges TPI, Climate/0°C Isotherm, Crust/Plates), toggleable Unlit/Grid/Plates,
//    linear-light hillshading, sRGB output encoding, incandescent magma glow, and OVATION Prime auroral ovals.

export const GlobeUniformBytes = 240;

const UniformBlock = /* wgsl */ `
struct GlobeUniforms {
  viewProj: mat4x4f,
  eye: vec4f,         // xyz = camera ECEF, w = aspect
  sun: vec4f,         // xyz = sun ECEF unit dir, w = seaLevel
  right: vec4f,       // xyz = camera right, w = tanHalfFov
  up: vec4f,          // xyz = camera up, w = isHadean (1 if oceanless magma world)
  forward: vec4f,     // xyz = camera forward, w = planetRadius
  j2000X: vec4f,      // xyz = J2000 +X in ECEF, w = viewportWidthPx
  j2000Y: vec4f,      // xyz = J2000 +Y in ECEF, w = viewportHeightPx
  j2000Z: vec4f,      // xyz = J2000 +Z in ECEF, w = showTectonicPlates (1 = on, 0 = off)
  auroraDipole: vec4f,// xyz = magnetic north dipole ECEF, w = ovalLatRad
  auroraParams: vec4f,// x = ovalWidthRad, y = intensity, z = oxygenShare, w = timeSec
  inspectParams: vec4f,// x = lens (0..5), y = showGrid (0/1), z = flatLit (0/1), w = unused
};
`;

export const SpaceBackdropWgsl = /* wgsl */ `
${UniformBlock}

@group(0) @binding(0) var<uniform> u: GlobeUniforms;
@group(0) @binding(1) var mwTex: texture_2d<f32>;
@group(0) @binding(2) var mwSamp: sampler;

struct FullVert {
  @builtin(position) clip: vec4f,
  @location(0) ndc: vec2f,
};

@vertex fn corner(@builtin(vertex_index) i: u32) -> FullVert {
  let xy = vec2f(f32((i & 1u) << 2u) - 1.0, 1.0 - f32((i & 2u) << 1u));
  return FullVert(vec4f(xy, 0.9999, 1.0), xy);
}

@fragment fn backdrop(in: FullVert) -> @location(0) vec4f {
  let sx = in.ndc.x * u.eye.w * u.right.w;
  let sy = in.ndc.y * u.right.w;
  let ray = normalize(u.forward.xyz + u.right.xyz * sx + u.up.xyz * sy);

  // Closest distance from planet centre (0,0,0) to view ray -> atmospheric halo outside limb.
  let proj = max(0.0, -dot(u.eye.xyz, ray));
  let closest = length(u.eye.xyz + ray * proj);
  let rim = max(0.0, closest - 1.0);
  let halo = exp(-rim * 22.0) * 0.55 + exp(-rim * 6.5) * 0.14;

  // Rotate ECEF ray -> J2000 equatorial -> Galactic (IAU 1958 / Hipparcos) and sample 8K NASA Gaia Milky Way.
  let j = vec3f(dot(ray, u.j2000X.xyz), dot(ray, u.j2000Y.xyz), dot(ray, u.j2000Z.xyz));
  let gx = dot(j, vec3f(-0.0548755604, -0.8734370902, -0.4838350155));
  let gy = dot(j, vec3f( 0.4941094279, -0.4448296300,  0.7469822445));
  let gz = dot(j, vec3f(-0.8676661490, -0.1980763734,  0.4559837762));
  let glon = atan2(gy, gx);
  let mwU = fract(0.5 - glon / 6.28318530718);
  // Three.js uploads the shared Milky Way with flipY = true (North Galactic Pole at v = 1.0, matching radiance.ts; DREV-023).
  let mwV = 0.5 + asin(clamp(gz, -1.0, 1.0)) / 3.14159265359;
  // mwTex is bound as rgba8unorm-srgb (shared directly with Three.js sky dome), so hardware decodes sRGB -> linear (DREV-023).
  let mwLin = max(textureSampleLevel(mwTex, mwSamp, vec2f(mwU, mwV), 0.0).rgb, vec3f(0.0)) * 0.36;

  let sunSide = smoothstep(-0.25, 0.55, dot(ray, u.sun.xyz));
  let earthGlow = vec3f(0.06, 0.24, 0.88);
  let hadeanGlow = vec3f(0.90, 0.14, 0.02);
  let glowColor = mix(earthGlow, hadeanGlow, u.up.w);
  let bgLin = vec3f(0.0006, 0.0011, 0.0022) + mwLin + glowColor * halo * (0.08 + 0.92 * sunSide);
  return vec4f(pow(max(bgLin, vec3f(0.0)), vec3f(1.0 / 2.2)), 1.0);
}
`;

export const GlobeStarsWgsl = /* wgsl */ `
${UniformBlock}

@group(0) @binding(0) var<uniform> u: GlobeUniforms;

struct StarIn {
  @builtin(vertex_index) vid: u32,
  @location(0) dirFlag: vec4f,  // xyz = J2000 dir (star) or ECEF dir (planet), w = 0 star / 1 planet
  @location(1) colMag: vec4f,   // rgb = linear Planckian B-V colour, w = Vmag
};

struct StarOut {
  @builtin(position) clip: vec4f,
  @location(0) local: vec2f,
  @location(1) color: vec3f,
  @location(2) mag: f32,
};

@vertex fn projectStar(in: StarIn) -> StarOut {
  var corners = array<vec2f, 6>(
    vec2f(-1.0, -1.0), vec2f(1.0, -1.0), vec2f(-1.0, 1.0),
    vec2f(-1.0,  1.0), vec2f(1.0, -1.0), vec2f( 1.0, 1.0)
  );
  let q = corners[in.vid];
  let rotated = u.j2000X.xyz * in.dirFlag.x + u.j2000Y.xyz * in.dirFlag.y + u.j2000Z.xyz * in.dirFlag.z;
  let dir = normalize(select(rotated, in.dirFlag.xyz, in.dirFlag.w > 0.5));

  // Project celestial direction onto orbital camera view plane.
  let vz = dot(dir, u.forward.xyz);
  if (vz <= 0.01) {
    return StarOut(vec4f(0.0, 0.0, 2.0, 1.0), q, vec3f(0.0), 20.0);
  }
  let vx = dot(dir, u.right.xyz) / (vz * u.eye.w * u.right.w);
  let vy = dot(dir, u.up.xyz) / (vz * u.right.w);
  let pxRadius = clamp(5.4 - in.colMag.w * 0.55, 1.6, 11.0);
  let off = vec2f(q.x * pxRadius * 2.0 / max(u.j2000X.w, 1.0), q.y * pxRadius * 2.0 / max(u.j2000Y.w, 1.0));
  return StarOut(vec4f(vx + off.x, vy + off.y, 0.9998, 1.0), q, in.colMag.rgb, in.colMag.w);
}

@fragment fn shadeStar(in: StarOut) -> @location(0) vec4f {
  let r = length(in.local);
  if (r > 1.0) { discard; }
  let circleMask = smoothstep(1.0, 0.22, r);
  let core = exp(-r * r * 22.0);
  let halo = exp(-r * 5.0) * smoothstep(2.5, -3.5, in.mag) * 0.30;
  let flux = pow(10.0, -0.4 * in.mag);
  let gain = pow(flux * 150.0, 0.50) * 0.42;
  let rgbLin = in.color * gain * (core + halo) * circleMask;
  return vec4f(pow(max(rgbLin, vec3f(0.0)), vec3f(1.0 / 2.2)), 1.0);
}
`;

export const GlobeMeshWgsl = /* wgsl */ `
${UniformBlock}

@group(0) @binding(0) var<uniform> u: GlobeUniforms;
@group(0) @binding(1) var weatherTex: texture_2d<f32>;
@group(0) @binding(2) var weatherSamp: sampler;

struct GlobeIn {
  @location(0) unitPos: vec3f,
  @location(1) normal: vec3f,
  @location(2) color: vec3f,
  @location(3) elev: f32,
  @location(4) crust: f32,
  @location(5) plate: vec2f,
  @location(6) diag: vec4f,
  @location(7) ocean: f32,
};

struct GlobeOut {
  @builtin(position) clip: vec4f,
  @location(0) worldPos: vec3f,
  @location(1) unitDir: vec3f,
  @location(2) smoothN: vec3f,
  @location(3) color: vec3f,
  @location(4) elev: f32,
  @location(5) crust: f32,
  @location(6) plate: vec2f,
  @location(7) diag: vec4f,
  @location(8) ocean: f32,
};

@vertex fn project(in: GlobeIn) -> GlobeOut {
  // Subtle relief exaggeration (5.0x Earth height, max r = 1.014 < MinDistance - NearClip = 1.040 so close zoom
  // never clips peaks or distorts the geodesic scale bar; matches smooth normals computed in GlobeMesh.cpp).
  let isHadean = u.up.w > 0.5;
  let isSea = in.ocean > 0.5;
  let relElev = select(select(in.elev - u.sun.w, 0.0, isSea), in.elev + 4000.0, isHadean);
  let r = 1.0 + clamp(relElev / u.forward.w, -0.002, 0.0028) * 5.0;
  let pos = in.unitPos * r;
  return GlobeOut(u.viewProj * vec4f(pos, 1.0), pos, in.unitPos, in.normal, in.color, in.elev, in.crust, in.plate, in.diag, in.ocean);
}

fn srgbToLin(c: vec3f) -> vec3f {
  return pow(max(c, vec3f(0.0)), vec3f(2.2));
}

fn contourLine(value: f32, stepSize: f32, widthPx: f32) -> f32 {
  let fw = max(fwidth(value), stepSize * 0.004);
  let dist = abs(fract(value / stepSize + 0.5) - 0.5) * stepSize;
  return 1.0 - smoothstep(0.0, fw * widthPx, dist);
}

// Integer PCG 3D hash (eliminates Metal/WebGPU f32 sin() diagonal banding artifacts).
fn pcg3(v: vec3i) -> f32 {
  var x = bitcast<u32>(v.x) * 1664525u + 1013904223u;
  var y = bitcast<u32>(v.y) * 1664525u + 1013904223u;
  var z = bitcast<u32>(v.z) * 1664525u + 1013904223u;
  x += y * z; y += z * x; z += x * y;
  x ^= x >> 16u; y ^= y >> 16u; z ^= z >> 16u;
  x += y * z;
  return f32(x & 0x00ffffffu) * (1.0 / 16777216.0);
}

fn noise3(p: vec3f) -> f32 {
  let i = vec3i(floor(p));
  let f = fract(p);
  let u = f * f * f * (f * (f * 6.0 - 15.0) + 10.0);
  let n00 = mix(pcg3(i + vec3i(0, 0, 0)), pcg3(i + vec3i(1, 0, 0)), u.x);
  let n10 = mix(pcg3(i + vec3i(0, 1, 0)), pcg3(i + vec3i(1, 1, 0)), u.x);
  let n01 = mix(pcg3(i + vec3i(0, 0, 1)), pcg3(i + vec3i(1, 0, 1)), u.x);
  let n11 = mix(pcg3(i + vec3i(0, 1, 1)), pcg3(i + vec3i(1, 1, 1)), u.x);
  return mix(mix(n00, n10, u.y), mix(n01, n11, u.y), u.z);
}

fn rotOctave(p: vec3f) -> vec3f {
  return vec3f(
    0.856 * p.x - 0.480 * p.y - 0.192 * p.z,
    0.192 * p.x + 0.640 * p.y - 0.744 * p.z,
    0.480 * p.x + 0.600 * p.y + 0.640 * p.z
  );
}

@fragment fn shade(in: GlobeOut) -> @location(0) vec4f {
  let isHadean = u.up.w > 0.5;
  let lens = i32(round(u.inspectParams.x));
  let showGrid = u.inspectParams.y > 0.5;
  let flatLit = u.inspectParams.z > 0.5;

  let aboveSea = in.elev - u.sun.w;
  let oceanMask = select(smoothstep(0.15, 0.85, in.ocean), 0.0, isHadean);
  let isWater = select(oceanMask * (1.0 - smoothstep(-35.0, 25.0, aboveSea)), 0.0, isHadean);
  let isDrySub0 = select((1.0 - oceanMask) * smoothstep(2.0, -35.0, aboveSea), 0.0, isHadean);
  let slopeDeg = degrees(atan(max(in.diag.x, 0.0)));
  let tpi = in.diag.y;
  let tempC = in.diag.z;
  let precip = in.diag.w;

  // Compute derivatives unconditionally in uniform control flow for crisp screen-space iso-lines.
  let fwTemp = max(fwidth(tempC) * 1.5, 0.45);
  let fwSlope = max(fwidth(slopeDeg) * 1.35, 0.9);
  let fwCrust = max(fwidth(in.crust) * 1.5, 900.0);

  // Smooth interpolated vertex normal (zero 55 km flat icosahedral facets under sunlight!).
  let sphereN = normalize(in.unitDir);
  let surfN = normalize(in.smoothN);
  let normal = normalize(mix(sphereN, surfN, mix(0.92, select(0.04, 0.42, lens > 0), isWater)));

  // Sample live global T42 weather atlas unconditionally (top 64 rows: cloud/precip/pressure/rh, bottom 64: u/v/T/vort).
  let wLon = atan2(sphereN.y, sphereN.x);
  let wLat = asin(clamp(sphereN.z, -1.0, 1.0));
  let absLatDeg = abs(degrees(wLat));
  let fwLat = max(fwidth(absLatDeg) * 1.4, 0.14);
  let wU = fract((wLon + 3.14159265359) / 6.28318530718);
  let wV = clamp((1.57079632679 - wLat) / 3.14159265359, 0.008, 0.992);
  let wTop = textureSampleLevel(weatherTex, weatherSamp, vec2f(wU, wV * 0.5), 0.0);
  let wBot = textureSampleLevel(weatherTex, weatherSamp, vec2f(wU, 0.5 + wV * 0.5), 0.0);
  let presHpa = 930.0 + wTop.b * 120.0;
  let isobarLine = contourLine(presHpa, 4.0, 1.05);

  let toEye = normalize(u.eye.xyz - in.worldPos);

  let sunSphere = dot(sphereN, u.sun.xyz);
  let sunSlope = max(dot(normal, u.sun.xyz), 0.0);
  let keyDir = normalize(-u.forward.xyz * 0.72 + u.up.xyz * 0.52 - u.right.xyz * 0.45);
  let reliefHill = max(dot(normal, keyDir), 0.0);

  // Linear-space illumination (encoded to sRGB at fragment end so darks, twilight & aurora never crush).
  let dayMask = select(smoothstep(-0.16, 0.18, sunSphere), 1.0, flatLit);
  let twilightBelt = select(exp(-pow((sunSphere + 0.01) / 0.095, 2.0)), 0.0, flatLit);
  let diagAmbient = select(0.0, 0.16, lens > 0);
  let dayLight = select(
    (0.16 + diagAmbient * 0.4 + 0.92 * mix(sunSlope, reliefHill, 0.30)) * dayMask,
    0.72 + 0.34 * reliefHill,
    flatLit
  );
  let nightLight = select((0.014 + diagAmbient + 0.010 * reliefHill) * (1.0 - dayMask), 0.0, flatLit);
  let sunTint = select(mix(vec3f(0.32, 0.48, 0.92), vec3f(1.0, 0.97, 0.90), dayMask), vec3f(1.0), flatLit || lens > 0);
  let twilightGlow = select(vec3f(0.75, 0.16, 0.03) * twilightBelt * 0.18 * select(1.0, 0.4, isHadean), vec3f(0.0), lens > 0);

  // Per-pixel bathymetry in linear space (Lens 0: Natural).
  let depth = max(0.0, -aboveSea);
  let shelf = exp(-depth / 340.0);
  let ridge = exp(-depth / 2200.0);
  let trench = smoothstep(3800.0, 6200.0, depth);
  var waterColor = mix(vec3f(0.0025, 0.016, 0.062), vec3f(0.010, 0.072, 0.185), ridge);
  waterColor = mix(waterColor, vec3f(0.022, 0.165, 0.265), shelf * 0.80);
  waterColor = mix(waterColor, vec3f(0.0005, 0.003, 0.016), trench * 0.85);

  let subContinent = smoothstep(5000.0, 18000.0, in.crust) * isWater * select(1.0, 0.0, isHadean);
  let marginDist = abs(in.crust - 10000.0);
  let marginLine = (1.0 - smoothstep(0.0, fwCrust, marginDist)) * isWater * select(1.0, 0.0, isHadean);
  waterColor = mix(waterColor, vec3f(0.032, 0.105, 0.118), subContinent * 0.38);
  waterColor = mix(waterColor, vec3f(0.24, 0.48, 0.52), marginLine * 0.32);

  // Rotated integer-PCG per-pixel land micro-texture (zero diagonal banding, zero honeycomb!).
  let microTex = (noise3(sphereN * 64.0) * 0.65 + noise3(rotOctave(sphereN) * 176.0) * 0.35 - 0.5);
  let rockMix = select(smoothstep(1850.0, 3200.0, aboveSea) * 0.36, 0.0, isHadean);
  let colLin = pow(max(in.color, vec3f(0.0)), vec3f(2.05));
  let landBase = mix(colLin, vec3f(0.20, 0.17, 0.14), rockMix * (1.0 - smoothstep(0.75, 0.90, in.color.b)));
  let landColor = landBase * (1.0 + microTex * 0.16 * select(1.0, 0.3, isHadean));
  var baseAlbedo = mix(landColor, waterColor, isWater);
  var diagEmissive = vec3f(0.0);

  // Lens 1: Sub-Sea & Elevation Hypsometry — highlights sub-sea continental basins, canyons & deep trenches.
  if (lens == 1) {
    let seaCol0 = srgbToLin(vec3f(0.294, 0.082, 0.471)); // #4b1578 deep trench
    let seaCol1 = srgbToLin(vec3f(0.106, 0.212, 0.533)); // #1b3688 abyssal plain
    let seaCol2 = srgbToLin(vec3f(0.141, 0.659, 0.769)); // #24a8c4 shelf
    let basinMag = srgbToLin(vec3f(0.875, 0.220, 0.659)); // #df38a8 flooded continental basin / canyon
    let trenchVio = srgbToLin(vec3f(0.565, 0.220, 1.000)); // deep oceanic trench
    var seaHypso = mix(seaCol2, seaCol1, smoothstep(0.0, 2600.0, depth));
    seaHypso = mix(seaHypso, seaCol0, smoothstep(2600.0, 5600.0, depth));
    let subBasinW = smoothstep(7500.0, 16500.0, in.crust) * smoothstep(5.0, 75.0, depth);
    let subCanyonW = smoothstep(-35.0, -240.0, tpi) * smoothstep(25.0, 200.0, depth);
    seaHypso = mix(seaHypso, basinMag, clamp(subBasinW * 0.82 + subCanyonW * 0.45, 0.0, 0.95));
    seaHypso = mix(seaHypso, trenchVio, smoothstep(4200.0, 6200.0, depth) * 0.75);

    let landH = max(0.0, select(aboveSea, in.elev + 4000.0, isHadean));
    let l0 = srgbToLin(vec3f(0.239, 0.549, 0.275)); // #3d8c46 lowland
    let l1 = srgbToLin(vec3f(0.478, 0.651, 0.267)); // upland
    let l2 = srgbToLin(vec3f(0.847, 0.608, 0.220)); // #d89b38 highland
    let l3 = srgbToLin(vec3f(0.780, 0.345, 0.196)); // alpine
    let l4 = srgbToLin(vec3f(0.957, 0.945, 0.918)); // #f4f1ea summit
    var landHypso = mix(l0, l1, smoothstep(0.0, 650.0, landH));
    landHypso = mix(landHypso, l2, smoothstep(650.0, 2100.0, landH));
    landHypso = mix(landHypso, l3, smoothstep(2100.0, 4200.0, landH));
    landHypso = mix(landHypso, l4, smoothstep(4200.0, 6200.0, landH));

    let drySubCol = srgbToLin(vec3f(1.000, 0.302, 0.141)); // #ff4d24 dry sub-sea continental basin / rift
    var landOrDry = mix(landHypso, drySubCol, isDrySub0 * 0.90);
    baseAlbedo = mix(landOrDry, seaHypso, isWater);
    // Crisp glowing shoreline contour at 0 m ASL along connected ocean coasts + coral pop on dry sub-0 basins.
    let zeroRing = select(exp(-abs(aboveSea) / 26.0) * smoothstep(0.05, 0.45, oceanMask), 0.0, isHadean);
    diagEmissive += vec3f(0.20, 0.92, 0.96) * zeroRing * 0.42 * (0.45 + 0.55 * dayMask);
    diagEmissive += vec3f(1.00, 0.34, 0.12) * isDrySub0 * 0.28 * (0.45 + 0.55 * dayMask);
  } else if (lens == 2) {
    // Lens 2: Slope / Mountains (0° flat slate -> 18° amber hill -> 35°+ red/magenta cliff walls).
    let s0 = srgbToLin(vec3f(0.106, 0.141, 0.204)); // #1b2434 flat
    let s1 = srgbToLin(vec3f(0.141, 0.471, 0.447)); // #247872 gentle slope
    let s2 = srgbToLin(vec3f(0.878, 0.647, 0.157)); // #e0a528 hills / mountain flanks
    let s3 = srgbToLin(vec3f(0.910, 0.196, 0.196)); // #e83232 steep mountain wall
    let s4 = srgbToLin(vec3f(1.000, 0.329, 0.784)); // #ff54c8 sheer cliff / escarpment
    var col = mix(s0, s1, smoothstep(0.0, 10.0, slopeDeg));
    col = mix(col, s2, smoothstep(10.0, 21.0, slopeDeg));
    col = mix(col, s3, smoothstep(21.0, 34.0, slopeDeg));
    col = mix(col, s4, smoothstep(34.0, 52.0, slopeDeg));
    // Dim flat open ocean slightly while keeping submarine canyons & trenches clearly visible.
    col = mix(col, col * vec3f(0.32, 0.46, 0.65), isWater * (1.0 - smoothstep(6.0, 18.0, slopeDeg)));
    baseAlbedo = col;
    let mtnLine = 1.0 - smoothstep(0.0, fwSlope, abs(slopeDeg - 18.0));
    let cliffLine = 1.0 - smoothstep(0.0, fwSlope, abs(slopeDeg - 35.0));
    diagEmissive += (vec3f(0.95, 0.72, 0.18) * mtnLine * 0.18 + vec3f(1.0, 0.35, 0.85) * cliffLine * 0.30) * (0.4 + 0.6 * dayMask);
  } else if (lens == 3) {
    // Lens 3: Holes / Canyons / Ridges (smoothed regional TPI over clear continent/ocean context + dry sub-0 pop).
    let holeDeep = srgbToLin(vec3f(0.608, 0.173, 1.000)); // #9b2cff deep canyon / rift / hole
    let holeMid  = srgbToLin(vec3f(0.094, 0.722, 1.000)); // #18b8ff valley / depression
    let drySub0  = srgbToLin(vec3f(1.000, 0.260, 0.120)); // #ff421f DRY sub-0 continental basin / rift
    let sub0Wet  = srgbToLin(vec3f(0.860, 0.180, 0.580)); // #db2e94 flooded shelf canyon / fjord
    let ridgeMid = srgbToLin(vec3f(0.941, 0.612, 0.141)); // #f09c24 ridge
    let peakHigh = srgbToLin(vec3f(1.000, 0.949, 0.690)); // #fff2b0 peak / crest

    // Keep unmistakable landmass vs ocean context so you always know where continents, coasts, and dry holes sit.
    let tpiLand = mix(srgbToLin(vec3f(0.245, 0.255, 0.205)), landColor * 0.62, 0.45);
    let tpiSea  = mix(srgbToLin(vec3f(0.048, 0.088, 0.155)), srgbToLin(vec3f(0.082, 0.148, 0.220)), shelf * 0.65);
    var col = mix(tpiLand, tpiSea, isWater);

    let negT = clamp(-tpi / 460.0, 0.0, 1.0);
    let posT = clamp( tpi / 460.0, 0.0, 1.0);
    // Keep land relief vivid while toning down abyssal seafloor noise so continental canyons & holes lead the eye.
    let relGain = mix(1.0, 0.48, isWater * smoothstep(200.0, 2000.0, depth));
    col = mix(col, holeMid, smoothstep(0.05, 0.40, negT) * relGain);
    col = mix(col, holeDeep, smoothstep(0.40, 0.92, negT) * relGain);
    col = mix(col, ridgeMid, smoothstep(0.06, 0.46, posT) * relGain);
    col = mix(col, peakHigh, smoothstep(0.46, 0.95, posT) * relGain);

    // Flooded coastal shelf canyons stay subtle magenta while DRY sub-0 continental basins/rifts blaze bright coral-orange!
    let wetShelfCut = isWater * smoothstep(-40.0, -240.0, tpi) * smoothstep(2.0, 120.0, depth) * (1.0 - smoothstep(1200.0, 2800.0, depth));
    col = mix(col, sub0Wet, wetShelfCut * 0.62);
    col = mix(col, drySub0, isDrySub0 * 0.90);
    baseAlbedo = col;

    // Crisp shoreline at 0 m ASL along real ocean coasts + glowing highlight on dry sub-0 basins & deep land canyons!
    let coastLine = select(exp(-abs(aboveSea) / 26.0) * smoothstep(0.05, 0.45, oceanMask), 0.0, isHadean);
    diagEmissive += vec3f(0.84, 0.94, 0.88) * coastLine * 0.44 * (0.45 + 0.55 * dayMask);
    diagEmissive += vec3f(0.24, 0.64, 1.00) * smoothstep(0.42, 0.92, negT) * (1.0 - isWater * 0.72) * 0.26 * (0.4 + 0.6 * dayMask);
    diagEmissive += vec3f(1.00, 0.30, 0.12) * isDrySub0 * 0.42 * (0.45 + 0.55 * dayMask);
  } else if (lens == 4) {
    // Lens 4: Annual Climate Belts derived from simulated annual temperature & precipitation (DREV-043),
    // plus glowing 0°C freezing isotherm and faint ±23.5° Tropic / ±66.5° Polar latitude reference circles.
    let afCol = srgbToLin(vec3f(0.039, 0.431, 0.220)); // #0a6e38 Wet tropical
    let awCol = srgbToLin(vec3f(0.235, 0.706, 0.294)); // #3cb44b Subhumid tropical
    let bwHot = srgbToLin(vec3f(0.878, 0.353, 0.169)); // #e05a2b Hot desert
    let bwCld = srgbToLin(vec3f(0.831, 0.635, 0.416)); // #d4a26a Cold desert
    let bsCol = srgbToLin(vec3f(0.910, 0.722, 0.294)); // #e8b84b Steppe / semi-arid
    let csCol = srgbToLin(vec3f(0.761, 0.839, 0.251)); // #c2d640 Warm dry-subtropical
    let cfCol = srgbToLin(vec3f(0.353, 0.722, 0.329)); // #5ab854 Temperate
    let dfCol = srgbToLin(vec3f(0.102, 0.533, 0.588)); // #1a8896 Boreal / Taiga
    let etCol = srgbToLin(vec3f(0.541, 0.620, 0.769)); // #8a9ec4 Tundra
    let efCol = srgbToLin(vec3f(0.863, 0.933, 1.000)); // #dceeff Polar ice cap

    // Smoothly classify humid belts by temperature: Polar -> Tundra -> Taiga -> Temperate -> Subtropical -> Tropical.
    let tropCol = mix(awCol, afCol, smoothstep(1.35, 1.85, precip));
    let subMask = smoothstep(11.5, 13.5, tempC) * (1.0 - smoothstep(17.0, 19.0, tempC)) * (1.0 - smoothstep(0.80, 1.15, precip));
    var humid = mix(efCol, etCol, smoothstep(-9.5, -6.5, tempC));
    humid = mix(humid, dfCol, smoothstep(-2.0, 0.5, tempC));
    humid = mix(humid, cfCol, smoothstep(5.0, 7.2, tempC));
    humid = mix(humid, csCol, subMask);
    humid = mix(humid, tropCol, smoothstep(17.0, 19.2, tempC));

    // Overlay Arid belt (BW desert / BS steppe) wherever precipitation falls below temperature-scaled aridity threshold.
    let aridThr = max(0.14, 0.22 + tempC * 0.016);
    let nonPolar = smoothstep(-2.5, 0.5, tempC);
    let bwCol = mix(bwCld, bwHot, smoothstep(13.0, 18.0, tempC));
    let steppeW = (1.0 - smoothstep(aridThr * 0.82, aridThr * 1.12, precip)) * nonPolar;
    let desertW = (1.0 - smoothstep(aridThr * 0.42, aridThr * 0.62, precip)) * nonPolar;
    var landBelt = mix(humid, bsCol, steppeW);
    landBelt = mix(landBelt, bwCol, desertW);

    // Muted thermal ocean zones so continental climate belts read effortlessly against ocean currents.
    let seaPolar = srgbToLin(vec3f(0.10, 0.17, 0.30));
    let seaTemp  = srgbToLin(vec3f(0.06, 0.20, 0.34));
    let seaTrop  = srgbToLin(vec3f(0.08, 0.30, 0.40));
    var seaBelt = mix(seaPolar, seaTemp, smoothstep(0.0, 10.0, tempC));
    seaBelt = mix(seaBelt, seaTrop, smoothstep(14.0, 23.0, tempC));

    baseAlbedo = mix(landBelt, seaBelt, isWater);
    let tropicLine = 1.0 - smoothstep(0.0, fwLat, abs(absLatDeg - 23.44));
    let polarLine = 1.0 - smoothstep(0.0, fwLat, abs(absLatDeg - 66.56));
    let freezeLine = 1.0 - smoothstep(0.0, fwTemp, abs(tempC));
    diagEmissive += vec3f(0.95, 0.98, 1.0) * freezeLine * 0.62 * (0.45 + 0.55 * dayMask);
    diagEmissive += vec3f(1.0, 0.84, 0.35) * tropicLine * 0.30 * (0.45 + 0.55 * dayMask);
    diagEmissive += vec3f(0.62, 0.88, 1.0) * polarLine * 0.32 * (0.45 + 0.55 * dayMask);
  } else if (lens == 5) {
    // Lens 5: Crust thickness (0..64 km felsic crust) + continental margin contour.
    let crustKm = in.crust * 0.001;
    let c0 = srgbToLin(vec3f(0.051, 0.110, 0.220)); // #0d1c38 oceanic crust
    let c1 = srgbToLin(vec3f(0.133, 0.596, 0.659)); // #2298a8 shelf margin
    let c2 = srgbToLin(vec3f(0.247, 0.486, 0.345)); // #3f7c58 craton
    let c3 = srgbToLin(vec3f(0.878, 0.588, 0.165)); // #e0962a thick continent
    let c4 = srgbToLin(vec3f(0.949, 0.220, 0.157)); // #f23828 orogen root
    var col = mix(c0, c1, smoothstep(0.0, 9.0, crustKm));
    col = mix(col, c2, smoothstep(9.0, 22.0, crustKm));
    col = mix(col, c3, smoothstep(22.0, 42.0, crustKm));
    col = mix(col, c4, smoothstep(42.0, 62.0, crustKm));
    baseAlbedo = col;
    let shelfEdge = 1.0 - smoothstep(0.0, fwCrust, marginDist);
    diagEmissive += vec3f(0.45, 0.92, 0.95) * shelfEdge * 0.32 * (0.45 + 0.55 * dayMask);
  } else if (lens == 6) {
    // Lens 6: Live Planetary Weather & Wind (pressure anomalies, 4 hPa isobars, clouds, rain radar & animated wind streams).
    let wCloud = wTop.r;
    let wPrecip = wTop.g;
    let wWindE = (wBot.r - 0.5) * 130.0;
    let wWindN = (wBot.g - 0.5) * 130.0;
    let wSpd = length(vec2f(wWindE, wWindN));

    // Muted natural continents/ocean base so live weather systems pop with full contrast.
    var col = mix(baseAlbedo * 0.72, srgbToLin(vec3f(0.08, 0.11, 0.17)), 0.35);

    // Synoptic pressure tint: indigo-violet LOW cyclones (deep crimson-violet in hurricane cores) vs warm amber HIGHs.
    let lowW = smoothstep(1010.0, 986.0, presHpa);
    let hurrW = smoothstep(984.0, 950.0, presHpa);
    let highW = smoothstep(1015.0, 1028.0, presHpa);
    col = mix(col, srgbToLin(vec3f(0.26, 0.14, 0.52)), lowW * 0.45);
    col = mix(col, srgbToLin(vec3f(0.62, 0.10, 0.45)), hurrW * 0.55);
    col = mix(col, srgbToLin(vec3f(0.90, 0.72, 0.36)), highW * 0.28);

    // Swirling live cloud cover draped over the globe (bounded dual-phase wind advection, zero long-run shear!).
    let rawEast = vec3f(-sphereN.y, sphereN.x, 0.0);
    let eastLen = length(rawEast);
    let eastDir = select(vec3f(1.0, 0.0, 0.0), rawEast / max(eastLen, 1e-4), eastLen > 1e-4);
    let northDir = normalize(cross(sphereN, eastDir));
    let windVec = eastDir * wWindE + northDir * wWindN;
    let windUnit = windVec / max(wSpd, 0.5);

    let cloudCycle = u.auroraParams.w * 0.08;
    let cp0 = fract(cloudCycle);
    let cp1 = fract(cloudCycle + 0.5);
    let cw0 = 1.0 - abs(2.0 * cp0 - 1.0);
    let cw1 = 1.0 - cw0;
    let cShift0 = normalize(sphereN - windUnit * (cp0 * 0.045));
    let cShift1 = normalize(sphereN - windUnit * (cp1 * 0.045));
    let cN0 = (noise3(cShift0 * 18.0) - 0.5) * 0.24 + (noise3(rotOctave(cShift0) * 44.0) - 0.5) * 0.13;
    let cN1 = (noise3(cShift1 * 18.0 + vec3f(5.3, 11.7, 3.1)) - 0.5) * 0.24
            + (noise3(rotOctave(cShift1) * 44.0 + vec3f(9.1, 4.7, 13.3)) - 0.5) * 0.13;
    let cloudWarp = cN0 * cw0 + cN1 * cw1;
    let cloudMask = smoothstep(0.08, 0.88, wCloud + cloudWarp * smoothstep(0.04, 0.25, wCloud));
    let cloudLit = srgbToLin(vec3f(0.92, 0.95, 0.99));
    col = mix(col, cloudLit, cloudMask * 0.84);

    // Active Doppler rain & thunderstorm radar reflectivity using live weather-atlas temperature (wBot.b; DREV-043)
    // plus pulsing electric-white lightning glint on severe convective cores & warm ochre desert dust plumes!
    let wRh = wTop.a;
    let wTempC = wBot.b * 90.0 - 45.0;
    let dustRadar = (1.0 - isWater) * smoothstep(0.52, 0.28, wRh) * smoothstep(3.4, 9.5, wSpd) * smoothstep(2.0, 12.0, wTempC) * (1.0 - smoothstep(0.05, 0.25, wPrecip));
    col = mix(col, srgbToLin(vec3f(0.86, 0.50, 0.18)), dustRadar * 0.65);

    let rainCore = smoothstep(0.08, 0.82, wPrecip);
    let rDrizzle = srgbToLin(vec3f(0.14, 0.84, 1.00));
    let rSteady  = srgbToLin(vec3f(0.24, 0.92, 0.42));
    let rHeavy   = srgbToLin(vec3f(1.00, 0.78, 0.14));
    let rStorm   = srgbToLin(vec3f(1.00, 0.20, 0.68));
    var radarCol = mix(rDrizzle, rSteady, smoothstep(0.10, 0.32, wPrecip));
    radarCol = mix(radarCol, rHeavy, smoothstep(0.32, 0.58, wPrecip));
    radarCol = mix(radarCol, rStorm, smoothstep(0.58, 0.88, wPrecip));
    col = mix(col, radarCol, rainCore * 0.88);

    // Subtle crackling electric-white lightning shimmer inside active convective thunderstorm cores.
    let stormCore = smoothstep(0.40, 0.78, wPrecip) * smoothstep(4.0, 16.0, wTempC);
    let boltSpark = pow(max(noise3(sphereN * 36.0 + vec3f(floor(u.auroraParams.w * 4.0) * 1.37)), 0.0), 6.0) * stormCore;

    // Fine high-aspect-ratio 11-tap dual-phase spherical LIC wind filaments (~5:1 slender streaks, zero polka dots,
    // separate per-phase ridge extraction so contrast stays constant across phase cross-fade).
    let flowFreq = 128.0;
    let flowCycle = u.auroraParams.w * 0.28;
    let p0 = fract(flowCycle);
    let p1 = fract(flowCycle + 0.5);
    let w0 = 1.0 - abs(2.0 * p0 - 1.0);
    let w1 = 1.0 - w0;
    let advGain = clamp(wSpd * 0.0026, 0.010, 0.052);
    var lic0 = 0.0;
    var lic1 = 0.0;
    for (var s = -5; s <= 5; s++) {
      let baseP = normalize(sphereN + windUnit * (f32(s) * 0.0036));
      lic0 += noise3(normalize(baseP - windUnit * (p0 * advGain)) * flowFreq);
      lic1 += noise3(normalize(baseP - windUnit * (p1 * advGain)) * flowFreq + vec3f(7.3, 13.1, 5.7));
    }
    let streak0 = smoothstep(0.555, 0.665, lic0 / 11.0);
    let streak1 = smoothstep(0.555, 0.665, lic1 / 11.0);
    let windStreak = (streak0 * w0 + streak1 * w1) * smoothstep(2.5, 16.0, wSpd);
    let windVis = windStreak * 0.42;

    baseAlbedo = col;
    let isoCol = mix(vec3f(0.42, 0.72, 1.0), vec3f(1.0, 0.80, 0.42), highW);
    diagEmissive += isoCol * isobarLine * 0.22 * (0.45 + 0.55 * dayMask);
    diagEmissive += vec3f(0.55, 0.92, 1.0) * windVis * (0.45 + 0.55 * dayMask);
    diagEmissive += radarCol * rainCore * 0.36 * (0.45 + 0.55 * dayMask);
    diagEmissive += vec3f(0.95, 0.62, 0.22) * dustRadar * 0.24 * (0.45 + 0.55 * dayMask);
    diagEmissive += vec3f(0.85, 0.92, 1.0) * boltSpark * 1.4;
  }

  // Incandescent Hadean magma ONLY on non-submerged volcanic crust (Natural lens or Hadean world).
  let magmaHeat = clamp((in.color.r - max(in.color.g * 1.45, in.color.b * 2.2)) * 2.4, 0.0, 1.0) * (1.0 - isWater);
  let magmaGlow = vec3f(1.65, 0.22, 0.015) * magmaHeat * (0.75 + 0.55 * in.color.r) * select(0.0, 1.0, lens == 0 || isHadean);

  // Atmospheric / volcanic rim glow in linear light.
  let fresnel = pow(clamp(1.0 - dot(sphereN, toEye), 0.0, 1.0), 3.2);
  let earthRim = mix(vec3f(0.012, 0.038, 0.14), vec3f(0.06, 0.28, 0.95), dayMask) + vec3f(0.75, 0.16, 0.03) * twilightBelt * 0.40;
  let rimColor = mix(earthRim, vec3f(0.92, 0.16, 0.02), u.up.w);
  let rim = rimColor * fresnel * (0.14 + 0.72 * dayMask + 0.28 * twilightBelt) * select(0.32, 1.0, lens == 0 && !flatLit);

  // Zoom-adaptive 3-tier cartographic elevation contours & bathymetric isobaths (toggled with G).
  let camAlt = max(length(u.eye.xyz) - 1.0, 0.01);
  let fineZoom = 1.0 - smoothstep(0.14, 0.48, camAlt);
  let midZoom = 1.0 - smoothstep(0.55, 1.40, camAlt);
  let landMask = 1.0 - isWater;
  let gridMult = select(0.0, 1.0, showGrid);
  let landFine = contourLine(aboveSea, 100.0, 0.85) * landMask * fineZoom * select(1.0, 0.4, isHadean) * gridMult;
  let landMid = contourLine(aboveSea, 250.0, 0.95) * landMask * midZoom * select(1.0, 0.5, isHadean) * gridMult;
  let landMajor = contourLine(aboveSea, 1000.0, 1.25) * landMask * gridMult;
  let seaFine = contourLine(depth, 500.0, 0.85) * isWater * fineZoom * select(1.0, 0.0, isHadean) * gridMult;
  let seaIsobath = contourLine(depth, 1500.0, 1.0) * isWater * select(1.0, 0.0, isHadean) * gridMult;

  // Closed global tectonic plate boundaries from S2 rigid-plate mosaic (toggled with T).
  let showPlates = u.j2000Z.w * select(1.0, 0.0, isHadean);
  let pDist = in.plate.x;
  let pKind = in.plate.y;
  let pCore = mix(0.0042, 0.0085, clamp(camAlt * 0.45, 0.0, 1.0));
  let pFw = max(fwidth(pDist) * 1.5, pCore * 0.85);
  let plateLine = (1.0 - smoothstep(pCore, pCore + pFw, pDist)) * showPlates;
  let convW = smoothstep(-0.15, -0.45, pKind);
  let divgW = smoothstep( 0.15,  0.45, pKind);
  let plateCol = mix(mix(vec3f(0.16, 0.68, 0.92), vec3f(0.92, 0.56, 0.05), divgW), vec3f(0.88, 0.07, 0.04), convW);

  // Crisp 15° lat/lon graticule lines with equator emphasis and antimeridian-safe derivative (toggled with G).
  let latDeg = degrees(asin(clamp(sphereN.z, -1.0, 1.0)));
  let lonDeg = degrees(atan2(sphereN.y, sphereN.x));
  let lonShift = degrees(atan2(-sphereN.y, -sphereN.x));
  let latStep = abs(fract(latDeg / 15.0 + 0.5) - 0.5) * 15.0;
  let lonStep = abs(fract(lonDeg / 15.0 + 0.5) - 0.5) * 15.0;
  let latFw = max(0.08, fwidth(latDeg) * 1.2);
  let lonFw = max(0.08, min(fwidth(lonDeg), fwidth(lonShift)) * 1.2);
  let latLine = 1.0 - smoothstep(0.0, latFw, latStep);
  let lonLine = 1.0 - smoothstep(0.0, lonFw, lonStep);
  let majorEq = 1.0 - smoothstep(0.0, max(0.12, fwidth(latDeg) * 1.6), abs(latDeg));
  let primeMeridian = (1.0 - smoothstep(0.0, max(0.14, lonFw * 1.35), abs(lonDeg))) * gridMult;
  let dateLine = (1.0 - smoothstep(0.0, max(0.14, lonFw * 1.35), abs(lonShift))) * gridMult;
  let gridAlpha = max(max(latLine, lonLine) * 0.10, majorEq * 0.18) * gridMult;

  let shore = select(0.0, exp(-abs(aboveSea) / 40.0) * smoothstep(0.05, 0.45, oceanMask) * select(0.26, 0.22, lens == 0), !isHadean);

  // Live OVATION Prime auroral ovals on the night hemisphere (suppressed in Unlit or diagnostic lenses).
  let magDipole = u.auroraDipole.xyz;
  let magLat = abs(asin(clamp(dot(sphereN, magDipole), -1.0, 1.0)));
  let rawNoon = u.sun.xyz - magDipole * dot(u.sun.xyz, magDipole);
  let noonDir = rawNoon / max(length(rawNoon), 1e-4);
  let magHoriz = sphereN - magDipole * dot(sphereN, magDipole);
  let magUnit = magHoriz / max(length(magHoriz), 1e-4);
  let midnight = -dot(magUnit, noonDir);
  let targetLat = u.auroraDipole.w - 0.061 * midnight;
  let dLat = (magLat - targetLat) / max(u.auroraParams.x, 0.025);
  let magLon = atan2(dot(magUnit, cross(magDipole, noonDir)), dot(magUnit, noonDir));
  let shimmer = 0.65 + 0.35 * sin(magLon * 11.0 + u.auroraParams.w * 0.55 + sin(magLon * 5.0 - u.auroraParams.w * 0.3) * 1.6);
  let mltGain = 0.38 + 0.92 * clamp(midnight * 0.5 + 0.5, 0.0, 1.0);
  let ovalMask = exp(-dLat * dLat) * (1.0 - smoothstep(-0.18, 0.06, sunSphere)) * mltGain * shimmer;
  let o2 = u.auroraParams.z;
  let auroraCol = mix(vec3f(0.08, 0.18, 0.95), vec3f(0.03, 0.88, 0.20), o2)
                + vec3f(0.55, 0.02, 0.05) * smoothstep(0.6, 1.6, abs(dLat)) * 0.35;
  let auroraGlow = auroraCol * ovalMask * clamp(u.auroraParams.y * 0.38, 0.0, 1.0) * select(0.0, 1.0, lens == 0 && !flatLit);

  var rgb = baseAlbedo * ((dayLight + nightLight) * sunTint + twilightGlow) + magmaGlow + auroraGlow + diagEmissive + rim;
  let dayVis = 0.35 + 0.65 * dayMask;
  rgb = mix(rgb, vec3f(0.012, 0.010, 0.008), landFine * 0.22 * dayVis);
  rgb = mix(rgb, vec3f(0.008, 0.007, 0.006), landMid * 0.32 * dayVis);
  rgb = mix(rgb, vec3f(0.003, 0.003, 0.003), landMajor * 0.52 * dayVis);
  rgb = mix(rgb, vec3f(0.06, 0.20, 0.42), max(seaFine * 0.14, seaIsobath * 0.22) * dayVis);
  rgb = mix(rgb, vec3f(0.68, 0.64, 0.48), shore * (0.28 + 0.72 * dayMask));
  let plateGain = select(0.82, 0.94, lens == 5);
  rgb = mix(rgb, plateCol, plateLine * plateGain * (0.48 + 0.52 * dayMask));
  rgb = mix(rgb, vec3f(0.58, 0.68, 0.86), gridAlpha * (0.42 + 0.58 * dayMask));
  // Subtle golden 0° Prime Meridian (UTC) & rose-amber ±180° International Date Line when G Grid is enabled.
  rgb = mix(rgb, vec3f(0.95, 0.80, 0.42), primeMeridian * 0.34 * (0.45 + 0.55 * dayMask));
  rgb = mix(rgb, vec3f(0.92, 0.52, 0.58), dateLine * 0.30 * (0.45 + 0.55 * dayMask));
  rgb = rgb / (vec3f(1.0) + rgb * 0.28);
  return vec4f(pow(max(rgb, vec3f(0.0)), vec3f(1.0 / 2.2)), 1.0);
}
`;
