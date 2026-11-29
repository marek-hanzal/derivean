// Cohesive depth-aware 3D volumetric Supercell Tornado & Rotating Wall Cloud raymarcher (~150 lines):
// Runs in CloudPass right after clouds with exact `sceneDist` occlusion so foreground hills cleanly occlude
// the funnel, distant horizon clouds NEVER bleed across the foreground trunk, and ground touchdown blends
// softly into the terrain with a boiling debris wedge, helical suction vortices, and internal lightning.
import { wgsl, wgslFn } from "three/tsl";
import { DensityWgsl } from "../../clouds/constant/density";
import { CloudParams, CloudSkyOf, CloudTextures } from "../../clouds/fn/cloudArgs";

export const tornadoMarchNode = wgslFn(`
fn volumetricTornado(
  baseColor: vec3f,
  camWorld: vec3f,
  direction: vec3f,
  sceneDist: f32,
  basePos: vec3f,
  funnelMeta: vec4f,
  spinMeta: vec4f,
  lifeMeta: vec4f,
  tornadoVortex: vec4f,
  sunDir: vec3f,
  sunLight: vec3f,
  skyLight: vec3f,
  skySide: vec3f,
  groundLight: vec3f,
  airVeil: vec4f,
  sphereRadius: f32,
  hasClouds: f32,
  ${CloudParams}
) -> vec3f {
  // funnelMeta: x = boundR (m), y = height (m), z = tipRadiusNorm, w = strength (0..1)
  // spinMeta:   x = timeSec, y = spinSign (+1/-1), z = lightningFlash, w = dustShare (0..1)
  let strength = funnelMeta.w;
  if (strength <= 0.01) { return baseColor; }

  let boundR = max(funnelMeta.x, 120.0);
  let height = max(funnelMeta.y, 900.0);
  let tipNorm = funnelMeta.z;

  // Fast ray vs bounding cylinder test (skips 95%+ of screen pixels in ~6 ops with zero texture fetches!).
  let o = (camWorld - basePos) / vec3f(boundR, height, boundR);
  let d = direction / vec3f(boundR, height, boundR);
  let a = d.x * d.x + d.z * d.z;
  var t0 = -1e9;
  var t1 = 1e9;
  if (a > 1e-10) {
    let b = 2.0 * (o.x * d.x + o.z * d.z);
    let c = o.x * o.x + o.z * o.z - 1.0;
    let disc = b * b - 4.0 * a * c;
    if (disc <= 0.0) { return baseColor; }
    let sq = sqrt(disc);
    t0 = (-b - sq) / (2.0 * a);
    t1 = (-b + sq) / (2.0 * a);
  } else if (o.x * o.x + o.z * o.z >= 1.0) {
    return baseColor;
  }
  if (abs(d.y) > 1e-6) {
    let ty0 = -o.y / d.y;
    let ty1 = (1.0 - o.y) / d.y;
    t0 = max(t0, min(ty0, ty1));
    t1 = min(t1, max(ty0, ty1));
  } else if (o.y < 0.0 || o.y > 1.0) {
    return baseColor;
  }
  t0 = max(t0, 0.5);
  // Exact pixel-perfect depth clamping against terrain! Foreground mountains ALWAYS occlude; behind hills never clip!
  t1 = min(t1, sceneDist);
  if (t1 <= t0) { return baseColor; }

  let steps = 32;
  let dt = (t1 - t0) / f32(steps);
  let timeSec = spinMeta.x;
  let spinSign = spinMeta.y;
  let flash = spinMeta.z;
  let dustShare = spinMeta.w;
  let touchdown = clamp(lifeMeta.x, 0.0, 1.0);
  let ropeOut = clamp(lifeMeta.y, 0.0, 1.0);
  let groundContact = clamp(lifeMeta.z, 0.0, 1.0);
  // Condensation tip descends from wall cloud (h ~ 0.72) down to ground (h = 0) during genesis,
  // and retracts back up into the wall cloud during rope-out dissipation!
  let hFloor = (1.0 - touchdown) * 0.72;
  let ropeFlex = 1.0 + ropeOut * 0.95;

  var scattered = vec3f(0.0);
  var trans = 1.0;

  for (var i = 0; i < 32; i++) {
    if (trans < 0.015) { break; }
    let t = t0 + (f32(i) + 0.5) * dt;
    let p = o + d * t;
    let h = clamp(p.y, 0.0, 1.0);

    // Aggressive flexing S-curve spine + twisting mesocyclone precession (becomes wild & sinuous in rope-out stage!).
    let bend = sin(h * 3.14159) * (0.28 + 0.72 * h) * ropeFlex;
    let sx = sin(timeSec * 0.42 + h * 4.4) * 0.19 * bend + cos(timeSec * 0.95 - h * 7.0) * 0.035 * bend;
    let sz = cos(timeSec * 0.37 + h * 3.9 + 1.2) * 0.19 * bend + sin(timeSec * 0.88 - h * 6.5) * 0.035 * bend;
    let rel = vec2f(p.x - sx, p.z - sz);
    let r = length(rel);

    // Three fused supercell structures driven smoothly by real lifecycle stages:
    // 1. Wide boiling ground debris wedge (erupts at touchdown, settles down during rope-out)
    // 2. Muscular twisting wedge/stovepipe trunk (descends from cloud base, thins into a rope when dying!)
    // 3. Massive brooding rotating mesocyclone wall-cloud collar (lowers first at genesis, fades last at death!)
    let debrisSkirt = exp(-h * 9.0) * 0.34 * groundContact;
    let trunkThin = mix(1.0, 0.30, ropeOut);
    let trunkProfile = mix(tipNorm, 0.25 * trunkThin, pow(h, 0.65));
    let wallCollar = pow(smoothstep(0.54, 0.96, h), 1.35) * 0.68;
    let outerR = trunkProfile + debrisSkirt + wallCollar;

    // Vertical visibility mask: wall cloud aloft is visible from genesis; trunk & ground debris follow touchdown!
    let collarMask = smoothstep(0.50, 0.72, h);
    let funnelMask = smoothstep(hFloor - 0.06, hFloor + 0.09, h);
    let skirtMask = exp(-h * 6.5) * groundContact;
    let stageMask = max(collarMask, max(funnelMask * mix(1.0, 0.42, ropeOut * ropeOut), skirtMask));

    if (stageMask > 0.01 && r < outerR * 1.42) {
      let phi = atan2(rel.y, rel.x);
      // Violent cyclonic helical rotation (faster near tight core, massive brooding roll in upper wall cloud).
      let twistSpeed = mix(4.8, 1.4, smoothstep(0.0, 0.85, h));
      let ang = spinSign * (timeSec * twistSpeed + h * 10.5);
      let ca = cos(ang);
      let sa = sin(ang);
      let rotXZ = vec2f(rel.x * ca - rel.y * sa, rel.x * sa + rel.y * ca);

      // Dual-octave 3D turbulence + 3-armed helical suction-vortex ribs carve menacing swirling bands!
      let nCoord1 = vec3f(rotXZ * (2.2 / max(outerR, 0.10)), h * 4.2 - timeSec * 0.68);
      let nCoord2 = vec3f(rotXZ * (5.4 / max(outerR, 0.10)) + vec2f(0.37, 0.61), h * 9.0 - timeSec * 1.35);
      let n1 = textureSampleLevel(shapes, repeat, nCoord1, 0.0).rg;
      let n2 = textureSampleLevel(shapes, repeat, nCoord2, 0.0).rg;
      let helixRib = 0.5 + 0.5 * sin(phi * 3.0 + spinSign * (h * 19.0 + timeSec * 5.2) + n1.r * 3.2);
      let ribWeight = (1.0 - smoothstep(0.58, 0.88, h)) * 0.45 + 0.25;
      let turbR = outerR * (0.76 + 0.46 * n1.r + 0.22 * (n2.g - 0.5) + 0.16 * (helixRib - 0.5) * ribWeight);

      let radial = 1.0 - smoothstep(turbR * 0.28, turbR * 1.12, r);
      // Dense churning condensation sheath + roiling vortex core (never an empty glass tube!).
      let coreMass = 0.78 + 0.22 * smoothstep(0.0, turbR * 0.40, r);
      let topBlend = 1.0 - smoothstep(0.90, 1.0, h);
      let softContact = smoothstep(0.0, 14.0, sceneDist - t);
      let dens = radial * coreMass * topBlend * softContact * stageMask * (0.52 + 0.85 * n1.g + 0.35 * n2.r) * strength;

      if (dens > 0.004) {
        // High optical extinction makes the tornado look heavy, opaque, violent & threatening!
        let sigma = dens * (0.048 / max(outerR * boundR / 90.0, 0.42));
        let passT = exp(-sigma * dt);

        let skirtW = exp(-h * 8.0) * (0.62 + 0.38 * dustShare);
        let collarW = smoothstep(0.55, 0.92, h);
        // Brooding charcoal-slate storm vapor, menacing near-black wall cloud base, earthy brown/ochre boiling debris skirt!
        let funnelCol = mix(vec3f(0.055, 0.068, 0.088), vec3f(0.24, 0.28, 0.33), smoothstep(0.15, 0.80, n1.r * 0.65 + helixRib * 0.35));
        let wallCol = mix(vec3f(0.045, 0.055, 0.075), vec3f(0.16, 0.19, 0.23), n1.g);
        let debrisCol = mix(vec3f(0.18, 0.14, 0.10), vec3f(0.46, 0.31, 0.18), dustShare);
        var albedo = mix(funnelCol, wallCol, collarW);
        albedo = mix(albedo, debrisCol, skirtW);

        // Strong directional 3D cylinder self-shading + dramatic rim light + internal mesocyclone lightning pulse!
        // Consistent Radiance units (E / pi) + overcast cloud attenuation on direct sunlight.
        let wallN = normalize(vec3f(rel.x, 0.22 * (h - 0.45), rel.y) + vec3f(1e-4, 0.0, 0.0));
        let sunSide = max(dot(wallN, sunDir), 0.0);
        let rim = pow(clamp(1.0 - abs(dot(wallN, direction)), 0.0, 1.0), 2.2);
        let coreFlash = exp(-r * r / max(outerR * outerR * 0.45, 0.02)) * (0.45 + 0.55 * collarW);
        let internalBolt = vec3f(0.68, 0.82, 1.45) * (flash * (0.28 + 0.72 * coreFlash));
        let directPass = 1.0 - 0.82 * airVeil.w;
        let invPi = 0.31831;

        let lit = albedo * ((skyLight * (0.55 + 0.45 * rim) + skySide * (0.45 + 0.55 * rim)
                + groundLight * (0.40 * skirtW) + sunLight * (0.95 * sunSide * directPass)) * invPi)
                + internalBolt * (0.25 + 0.65 * n1.g);

        scattered += trans * (1.0 - passT) * lit;
        trans *= passT;
      }
    }
  }

  // Distance atmospheric fade matching the unified overcast veil so far tornados dissolve into storm air.
  let farHaze = 1.0 - exp(-t0 * 0.000045);
  let hazeCol = mix(skySide * 0.31831, airVeil.xyz, airVeil.w * 0.85);
  let hazed = mix(scattered, hazeCol * (1.0 - trans), farHaze * 0.65);

  // Foreground cloud occlusion: attenuate the tornado by low/mid cloud optical depth along [0, t0] so a
  // foreground cloud between camera and funnel cleanly hides a distant tornado behind it (DREV-027).
  var frontCloudTrans = 1.0;
  if (hasClouds > 0.5 && t0 > 120.0 && trans < 0.995) {
    let cs = ${CloudSkyOf};
    let inv2R = select(0.0, 0.5 / sphereRadius, sphereRadius > 1000.0);
    let fSteps = 8;
    let fDt = t0 / f32(fSteps);
    var frontTau = 0.0;
    for (var fi = 0; fi < 8; fi++) {
      let ft = (f32(fi) + 0.5) * fDt;
      let fp = camWorld + direction * ft;
      let fdxz = fp.xz - camWorld.xz;
      let fpSph = vec3f(fp.x, fp.y + dot(fdxz, fdxz) * inv2R, fp.z);
      for (var fb = 0; fb < 2; fb++) {
        let fRange = cloudRange(cs, fb);
        if (fRange.z <= 0.0) { continue; }
        let fpDef = deformWallCloud(fpSph, tornadoVortex, fb).xyz;
        let fDens = max(bandCloudOf(cs, ${CloudTextures}, fb, fRange, smallRepeat(fb), cloudWind(cs, fb), cloudDrift(cs, fb), fpDef, cloudCell(cs, fpDef), 0.0, 0.0, 1.0).x, 0.0);
        frontTau += fDens * fDt;
      }
      if (frontTau > 6.0) { break; }
    }
    frontCloudTrans = exp(-frontTau);
  }
  return mix(baseColor, baseColor * trans + hazed, frontCloudTrans);
}
`, [wgsl(DensityWgsl)]);
