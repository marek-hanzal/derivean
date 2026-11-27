// WGSL shaders for the interactive 3D planet globe map:
// 1. Space background with starfield and atmospheric / volcanic limb glow.
// 2. Relief-displaced icosahedral planet mesh with topographic hillshade, day/night lighting,
//    incandescent magma glow, ocean specular glint, coastline edge, and 15° lat/lon graticule.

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
  let star = select(0.0, smoothstep(0.18, 0.0, length(local)) * (0.35 + 0.65 * fract(h * 19.3)), h > 0.986);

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
  @location(3) ocean: f32,
};

struct GlobeOut {
  @builtin(position) clip: vec4f,
  @location(0) worldPos: vec3f,
  @location(1) unitDir: vec3f,
  @location(2) color: vec3f,
  @location(3) elev: f32,
  @location(4) ocean: f32,
};

@vertex fn project(in: GlobeIn) -> GlobeOut {
  // Subtle relief exaggeration (6x Earth height) so mountain ranges and basins pop cleanly in 3D.
  let relElev = select(in.elev - u.sun.w, in.elev + 4000.0, u.up.w > 0.5);
  let r = 1.0 + clamp(relElev / u.forward.w, -0.004, 0.004) * 6.0;
  let pos = in.unitPos * r;
  return GlobeOut(u.viewProj * vec4f(pos, 1.0), pos, in.unitPos, in.color, in.elev, in.ocean);
}

@fragment fn shade(in: GlobeOut) -> @location(0) vec4f {
  let sphereN = normalize(in.unitDir);
  let flatN = normalize(cross(dpdx(in.worldPos), dpdy(in.worldPos)));
  // Ensure geometric slope normal points outward along the sphere normal.
  let slopeN = select(-flatN, flatN, dot(flatN, sphereN) >= 0.0);
  let normal = normalize(mix(sphereN, slopeN, select(0.55, 0.05, in.ocean > 0.5)));

  let toEye = normalize(u.eye.xyz - in.worldPos);
  let sunDir = normalize(u.sun.xyz);
  let ndl = dot(normal, sunDir);
  let sphereNdl = dot(sphereN, sunDir);

  // Keep night hemisphere softly illuminated so the user can inspect and teleport anywhere on the planet.
  let day = smoothstep(-0.18, 0.28, sphereNdl);
  let diffuse = max(ndl, 0.0) * 0.92 + mix(0.24, 0.32, day);

  // Detect incandescent Hadean magma or active rifts by warm volcanic chroma.
  let magmaHeat = clamp((in.color.r - max(in.color.g * 1.45, in.color.b * 2.2)) * 2.4, 0.0, 1.0);
  let magmaGlow = vec3f(1.45, 0.36, 0.06) * magmaHeat * (0.75 + 0.55 * in.color.r);

  // Subtle ocean specular glint.
  let halfVec = normalize(sunDir + toEye);
  let glint = in.ocean * day * pow(max(dot(sphereN, halfVec), 0.0), 48.0) * 0.45;

  // Atmospheric / volcanic rim scattering on the limb.
  let fresnel = pow(clamp(1.0 - dot(sphereN, toEye), 0.0, 1.0), 3.0);
  let rimColor = mix(vec3f(0.24, 0.55, 0.98), vec3f(0.96, 0.38, 0.12), u.up.w);
  let rim = rimColor * fresnel * (0.28 + 0.52 * day);

  // Crisp 15° lat/lon graticule lines with equator and prime-meridian emphasis.
  let latDeg = degrees(asin(clamp(sphereN.z, -1.0, 1.0)));
  let lonDeg = degrees(atan2(sphereN.y, sphereN.x));
  let latStep = abs(fract(latDeg / 15.0 + 0.5) - 0.5) * 15.0;
  let lonStep = abs(fract(lonDeg / 15.0 + 0.5) - 0.5) * 15.0;
  let latLine = 1.0 - smoothstep(0.0, max(0.08, fwidth(latDeg) * 1.2), latStep);
  let lonLine = 1.0 - smoothstep(0.0, max(0.08, fwidth(lonDeg) * 1.2), lonStep);
  let majorEq = 1.0 - smoothstep(0.0, max(0.12, fwidth(latDeg) * 1.6), abs(latDeg));
  let gridAlpha = max(max(latLine, lonLine) * 0.14, majorEq * 0.24);

  // Subtle coastline highlight where ocean meets land.
  let coast = select(0.0, (1.0 - smoothstep(0.0, 0.12, abs(in.ocean - 0.5))) * 0.22, u.up.w < 0.5);

  var rgb = in.color * diffuse + vec3f(1.0, 0.96, 0.88) * glint + magmaGlow + rim;
  rgb = mix(rgb, vec3f(0.82, 0.88, 0.96), gridAlpha);
  rgb = mix(rgb, vec3f(0.92, 0.95, 0.98), coast);
  // Gentle Reinhard tone mapping so incandescent magma stays rich and never clips harshly.
  rgb = rgb / (vec3f(1.0) + rgb * 0.35);
  return vec4f(rgb, 1.0);
}
`;
