// WGSL shaders for the interactive 3D planet globe map:
// 1. Space background with starfield and atmospheric / volcanic limb glow.
// 2. Relief-displaced icosahedral planet mesh with glare-free topographic hillshade,
//    incandescent magma glow, contour lines, submerged shelf preview, and 15° lat/lon graticule.

export const GlobeUniformBytes = 144;

export const SpaceBackdropWgsl = /* wgsl */ `
struct GlobeUniforms {
  viewProj: mat4x4f,
  eye: vec4f,         // xyz = camera ECEF, w = aspect
  sun: vec4f,         // xyz = sun ECEF unit dir, w = seaLevel
  right: vec4f,       // xyz = camera right, w = tanHalfFov
  up: vec4f,          // xyz = camera up, w = isHadean (1 if oceanless magma world)
  forward: vec4f,     // xyz = camera forward, w = planetRadius
};

@group(0) @binding(0) var<uniform> u: GlobeUniforms;

struct FullVert {
  @builtin(position) clip: vec4f,
  @location(0) ndc: vec2f,
};

@vertex fn corner(@builtin(vertex_index) i: u32) -> FullVert {
  let xy = vec2f(f32((i & 1u) << 2u) - 1.0, 1.0 - f32((i & 2u) << 1u));
  return FullVert(vec4f(xy, 0.9999, 1.0), xy);
}

fn starHash(p: vec2f) -> f32 {
  let q = fract(p * vec2f(123.34, 456.21));
  let d = dot(q, q + 45.32);
  return fract((q.x + d) * (q.y + d));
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

  // Deep space gradient + crisp procedural starfield anchored to sky direction.
  let starUv = vec2f(atan2(ray.y, ray.x), asin(clamp(ray.z, -1.0, 1.0))) * 85.0;
  let cell = floor(starUv);
  let local = fract(starUv) - 0.5;
  let h = starHash(cell);
  let star = select(0.0, (1.0 - smoothstep(0.0, 0.18, length(local))) * (0.35 + 0.65 * fract(h * 19.3)), h > 0.986);

  let sunSide = smoothstep(-0.35, 0.65, dot(ray, u.sun.xyz));
  let earthGlow = vec3f(0.18, 0.48, 0.96);
  let hadeanGlow = vec3f(0.95, 0.34, 0.09);
  let glowColor = mix(earthGlow, hadeanGlow, u.up.w);
  let bg = vec3f(0.015, 0.022, 0.036) + vec3f(star * 0.85, star * 0.9, star) + glowColor * halo * (0.45 + 0.55 * sunSide);
  return vec4f(bg, 1.0);
}
`;

export const GlobeMeshWgsl = /* wgsl */ `
struct GlobeUniforms {
  viewProj: mat4x4f,
  eye: vec4f,         // xyz = camera ECEF, w = aspect
  sun: vec4f,         // xyz = sun ECEF unit dir, w = seaLevel
  right: vec4f,       // xyz = camera right, w = tanHalfFov
  up: vec4f,          // xyz = camera up, w = isHadean
  forward: vec4f,     // xyz = camera forward, w = planetRadius
};

@group(0) @binding(0) var<uniform> u: GlobeUniforms;

struct GlobeIn {
  @location(0) unitPos: vec3f,
  @location(1) color: vec3f,
  @location(2) elev: f32,
  @location(3) crust: f32,
};

struct GlobeOut {
  @builtin(position) clip: vec4f,
  @location(0) worldPos: vec3f,
  @location(1) unitDir: vec3f,
  @location(2) color: vec3f,
  @location(3) elev: f32,
  @location(4) crust: f32,
};

@vertex fn project(in: GlobeIn) -> GlobeOut {
  // Subtle relief exaggeration (7x Earth height) on land so mountain chains pop cleanly in 3D; oceans stay smooth at seaLevel.
  let isHadean = u.up.w > 0.5;
  let relElev = select(max(0.0, in.elev - u.sun.w), in.elev + 4000.0, isHadean);
  let r = 1.0 + clamp(relElev / u.forward.w, -0.004, 0.004) * 7.0;
  let pos = in.unitPos * r;
  return GlobeOut(u.viewProj * vec4f(pos, 1.0), pos, in.unitPos, in.color, in.elev, in.crust);
}

fn contourLine(value: f32, stepSize: f32, widthPx: f32) -> f32 {
  let fw = max(fwidth(value), 1.0);
  let dist = abs(fract(value / stepSize + 0.5) - 0.5) * stepSize;
  return 1.0 - smoothstep(0.0, fw * widthPx, dist);
}

@fragment fn shade(in: GlobeOut) -> @location(0) vec4f {
  let isHadean = u.up.w > 0.5;
  let aboveSea = in.elev - u.sun.w;
  // Sub-pixel smooth ocean/land boundary directly from interpolated physical elevation (zero hex outlines!).
  let isWater = select(1.0 - smoothstep(-35.0, 25.0, aboveSea), 0.0, isHadean);

  let sphereN = normalize(in.unitDir);
  let rawD = cross(dpdx(in.worldPos), dpdy(in.worldPos));
  let flatN = select(sphereN, normalize(rawD), dot(rawD, rawD) > 1e-12);
  let slopeN = select(-flatN, flatN, dot(flatN, sphereN) >= 0.0);
  let normal = normalize(mix(sphereN, slopeN, mix(0.68, 0.05, isWater)));

  let toEye = normalize(u.eye.xyz - in.worldPos);

  // Even, glare-free cartographic hillshade (key light upper-left of camera, zero blinding sun reflection!).
  let keyDir = normalize(-u.forward.xyz * 0.72 + u.up.xyz * 0.52 - u.right.xyz * 0.45);
  let hill = max(dot(normal, keyDir), 0.0);
  let diffuse = 0.58 + 0.52 * hill;

  // Per-pixel bathymetry (shallow shelf -> slope -> abyssal basin -> deep trench).
  let depth = max(0.0, -aboveSea);
  let shelf = exp(-depth / 340.0);
  let ridge = exp(-depth / 2600.0);
  let trench = smoothstep(4600.0, 7500.0, depth);
  var waterColor = mix(vec3f(0.024, 0.095, 0.225), vec3f(0.062, 0.235, 0.405), ridge);
  waterColor = mix(waterColor, vec3f(0.115, 0.400, 0.520), shelf * 0.80);
  waterColor = mix(waterColor, vec3f(0.010, 0.036, 0.115), trench * 0.72);

  // Subtle submerged continental basement preview (true underlying felsic craton & shelf beneath the ocean!).
  let subContinent = smoothstep(5000.0, 18000.0, in.crust) * isWater * select(1.0, 0.0, isHadean);
  let marginDist = abs(in.crust - 10000.0);
  let marginLine = (1.0 - smoothstep(0.0, max(fwidth(in.crust) * 1.5, 900.0), marginDist)) * isWater * select(1.0, 0.0, isHadean);
  waterColor = mix(waterColor, vec3f(0.18, 0.34, 0.36), subContinent * 0.34);
  waterColor = mix(waterColor, vec3f(0.55, 0.76, 0.78), marginLine * 0.32);

  // Blend terrestrial biome with alpine bare rock per-pixel; snow comes from physical air temperature in vertex color!
  let rockMix = select(smoothstep(1850.0, 3200.0, aboveSea) * 0.38, 0.0, isHadean);
  let landColor = mix(in.color, vec3f(0.47, 0.43, 0.39), rockMix * (1.0 - smoothstep(0.75, 0.90, in.color.b)));
  let baseAlbedo = mix(landColor, waterColor, isWater);

  // Detect incandescent Hadean magma ONLY on non-submerged volcanic crust.
  let magmaHeat = clamp((in.color.r - max(in.color.g * 1.45, in.color.b * 2.2)) * 2.4, 0.0, 1.0) * (1.0 - isWater);
  let magmaGlow = vec3f(1.45, 0.36, 0.06) * magmaHeat * (0.75 + 0.55 * in.color.r);

  // Subtle atmospheric / volcanic rim glow on the planet horizon.
  let fresnel = pow(clamp(1.0 - dot(sphereN, toEye), 0.0, 1.0), 3.2);
  let rimColor = mix(vec3f(0.24, 0.55, 0.98), vec3f(0.96, 0.38, 0.12), u.up.w);
  let rim = rimColor * fresnel * 0.55;

  // Anti-aliased elevation contour lines: 500 m minor & 2000 m major on land, 1500 m isobaths under sea.
  let landMinor = contourLine(aboveSea, 500.0, 1.05) * (1.0 - isWater) * select(1.0, 0.5, isHadean);
  let landMajor = contourLine(aboveSea, 2000.0, 1.35) * (1.0 - isWater);
  let seaIsobath = contourLine(depth, 1500.0, 1.0) * isWater * select(1.0, 0.0, isHadean);

  // Crisp 15° lat/lon graticule lines with equator emphasis and antimeridian-safe derivative.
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
  let gridAlpha = max(max(latLine, lonLine) * 0.10, majorEq * 0.18);

  // Subtle shoreline accent right along elev == seaLevel.
  let shore = select(0.0, exp(-abs(aboveSea) / 40.0) * 0.22, !isHadean);

  var rgb = baseAlbedo * diffuse + magmaGlow + rim;
  rgb = mix(rgb, vec3f(0.10, 0.08, 0.06), landMinor * 0.26);
  rgb = mix(rgb, vec3f(0.06, 0.05, 0.04), landMajor * 0.46);
  rgb = mix(rgb, vec3f(0.32, 0.58, 0.78), seaIsobath * 0.16);
  rgb = mix(rgb, vec3f(0.86, 0.84, 0.74), shore);
  rgb = mix(rgb, vec3f(0.82, 0.88, 0.96), gridAlpha);
  rgb = rgb / (vec3f(1.0) + rgb * 0.30);
  return vec4f(rgb, 1.0);
}
`;
