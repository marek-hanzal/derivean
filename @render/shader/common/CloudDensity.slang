module CloudDensity;

// Shared 1:1 Slang port of @game/src/clouds/constant/density.ts:
// Reconstructs volumetric cloud extinction & ice share from the 6-layer RGBA32F WMO weather bands,
// 128^3 Perlin-Worley shapes volume, 32^3 Worley detail volume, and 33x1 empirical cover CDF LUT.
public static const float BROAD_REPEAT = 120000.0;
public static const float SMALL_REPEAT_0 = 7200.0;
public static const float SMALL_REPEAT_1 = 5400.0;
public static const float SMALL_REPEAT_2 = 3600.0;
public static const float DETAIL_REPEAT = 450.0;
public static const float STREAK_STRETCH = 2.3;
public static const float COVER_STEPS = 32.0;

public struct CloudSky {
    public float4 grid;       // xy: renderOrigin on weather grid in repeats, z: 1/span, w: cells
    public float4 steerDatum; // xy: renderOrigin in BroadRepeat, z: datum (renderOrigin.y), w: unused
    public float4 range0;     // x: low m, y: high m, z: active [0/1], w: maxPrecip
    public float4 range1;
    public float4 range2;
    public float4 drift0;     // xy: plain repeats, zw: streaked repeats
    public float4 drift1;
    public float4 drift2;
    public float4 wind01;     // xy: band 0 unit wind, zw: band 1 unit wind
    public float4 wind2Pad;   // xy: band 2 unit wind, zw: unused
};

public float4 cloudRange(CloudSky c, int band) {
    if (band == 0) return c.range0;
    if (band == 1) return c.range1;
    return c.range2;
}

public float4 cloudDrift(CloudSky c, int band) {
    if (band == 0) return c.drift0;
    if (band == 1) return c.drift1;
    return c.drift2;
}

public float2 cloudWind(CloudSky c, int band) {
    if (band == 0) return c.wind01.xy;
    if (band == 1) return c.wind01.zw;
    return c.wind2Pad.xy;
}

public float smallRepeat(int band) {
    if (band == 0) return SMALL_REPEAT_0;
    if (band == 1) return SMALL_REPEAT_1;
    return SMALL_REPEAT_2;
}

// Weather cell coordinates of a render-space point, eased and clamped so far-horizon rays never wrap behind eye.
public float2 cloudCell(CloudSky c, float3 p) {
    float2 uv = clamp(p.xz * c.grid.z + c.grid.xy, float2(0.0), float2(1.0));
    float2 at = uv * c.grid.w - 0.5;
    float2 part = frac(at);
    float halfTex = 0.5 / max(c.grid.w, 1.0);
    return clamp((floor(at) + part * part * (3.0 - 2.0 * part) + 0.5) / max(c.grid.w, 1.0),
                 float2(halfTex), float2(1.0 - halfTex));
}

float cloudForm(float3 characters, float billow) {
    if (billow < 0.55) return lerp(characters.g, characters.b, billow / 0.55);
    return lerp(characters.b, characters.r, (billow - 0.55) / 0.45);
}

float3 coverLevels(Sampler2D levels, float cover) {
    float at = (clamp(cover, 0.0, 1.0) * COVER_STEPS + 0.5) / (COVER_STEPS + 1.0);
    return levels.SampleLevel(float2(at, 0.5), 0.0).rgb;
}

// Manual bilinear filter on RGBA32F band array using nearest-clamp sampler (zero float32-filterable dependency; DREV-025).
public float4 sampleBands(Sampler2DArray bands, float2 uv, int layer, float dimsF) {
    float dims = max(dimsF, 1.0);
    float maxIdx = dims - 1.0;
    float2 f = clamp(uv, float2(0.0), float2(1.0)) * dims - 0.5;
    float2 i0 = floor(f);
    float2 t = clamp(f - i0, float2(0.0), float2(1.0));
    float2 c0 = (clamp(i0, float2(0.0), float2(maxIdx)) + 0.5) / dims;
    float2 c1 = (clamp(i0 + 1.0, float2(0.0), float2(maxIdx)) + 0.5) / dims;
    float lf = float(layer);
    float4 a = bands.SampleLevel(float3(c0.x, c0.y, lf), 0.0);
    float4 b = bands.SampleLevel(float3(c1.x, c0.y, lf), 0.0);
    float4 c = bands.SampleLevel(float3(c0.x, c1.y, lf), 0.0);
    float4 d = bands.SampleLevel(float3(c1.x, c1.y, lf), 0.0);
    return lerp(lerp(a, b, t.x), lerp(c, d, t.x), t.y);
}

// Returns float2(extinctionPerMetre, iceShare); x = -1.0 sentinel marks empty air cells for fast raymarching strides.
public float2 bandCloudOf(CloudSky c, Sampler2DArray bands, Sampler3D shapes, Sampler3D details,
                          Sampler2D levels, int band, float4 range, float size, float2 wind, float4 drift,
                          float3 p, float2 cell, float detailFade, float microFade, float farFilter) {
    float y = p.y + c.steerDatum.z;
    if (range.z <= 0.0 || y <= range.x || y >= range.y) return float2(-1.0, 0.0);
    float4 shape = sampleBands(bands, cell, band * 2, c.grid.w);
    if (shape.x < 0.01) return float2(-1.0, 0.0);
    float h = (y - shape.y) / max(shape.z - shape.y, 1.0);
    if (h <= 0.0 || h >= 1.0) return float2(0.0, 0.0);

    float4 form = sampleBands(bands, cell, band * 2 + 1, c.grid.w);
    float ice = form.x;
    float billow = form.y;
    float breadth = form.z;
    float streak = (band == 0) ? 0.0 : form.w;
    float tower = billow * breadth;
    float effStreak = (band == 2) ? max(streak, tower * 0.56 * smoothstep(0.15, 0.85, h)) : streak;

    float2 across = float2(-wind.y, wind.x);
    float towerLock = (band == 2) ? 0.0 : smoothstep(0.35, 0.78, tower);
    float effSize = lerp(size, SMALL_REPEAT_0, towerLock);
    float4 effDrift = lerp(drift, c.drift0, towerLock);

    float2 plain = p.xz / effSize + effDrift.xy;
    float alongCoord = dot(p.xz, wind) / (effSize * STREAK_STRETCH);
    float acrossCoord = dot(p.xz, across) / effSize;
    float shearAlong = (h - 0.5) * 0.20 * effStreak;
    float2 drawn = float2(alongCoord + shearAlong, acrossCoord) + effDrift.zw;

    float upright = lerp(1.0, 0.76, billow);
    float3 broad = float3(p.x / BROAD_REPEAT + c.steerDatum.x,
                          y / BROAD_REPEAT * upright,
                          p.z / BROAD_REPEAT + c.steerDatum.y);
    float3 wide = shapes.SampleLevel(broad, 0.0).rgb;
    float2 midWarp = (wide.rg - 0.5) * 0.92;
    float3 midCoord = float3(broad.x * 5.0 - broad.z * 3.0 + 0.17 + midWarp.x,
                             broad.y * 5.8 + 0.31,
                             broad.x * 3.0 + broad.z * 5.0 + 0.53 + midWarp.y);
    float3 mid = shapes.SampleLevel(midCoord, 0.0).rgb;

    float2 warpField = (wide.rg - 0.5) * 1.15 + (mid.rg - 0.5) * 0.65;
    float2 plainPos = plain + warpField;
    float2 drawnPos = drawn + warpField * float2(0.32, 0.52);

    float3 farBase = clamp((lerp(wide, mid, 0.46) - 0.5) * 1.28 + 0.5, float3(0.0), float3(1.0));
    float3 narrow = farBase;
    if (farFilter < 0.995) {
        float sampleY = y / effSize * upright;
        float3 rawNarrow = farBase;
        if (effStreak < 0.01) {
            rawNarrow = shapes.SampleLevel(float3(plainPos.x, sampleY, plainPos.y), 0.0).rgb;
        } else if (effStreak > 0.99) {
            rawNarrow = shapes.SampleLevel(float3(drawnPos.x, sampleY, drawnPos.y), 0.0).rgb;
        } else {
            float3 nPlain = shapes.SampleLevel(float3(plainPos.x, sampleY, plainPos.y), 0.0).rgb;
            float3 nDrawn = shapes.SampleLevel(float3(drawnPos.x, sampleY, drawnPos.y), 0.0).rgb;
            float3 avg = lerp(nPlain, nDrawn, effStreak);
            float varBoost = 1.0 / sqrt(max(1.0 - 2.0 * effStreak * (1.0 - effStreak), 0.5));
            rawNarrow = clamp((avg - 0.5) * varBoost + 0.5, float3(0.0), float3(1.0));
        }
        narrow = lerp(rawNarrow, farBase, farFilter);
    }

    float baseShare = lerp(0.18, 0.72, breadth);
    float3 field = clamp(lerp(narrow, lerp(wide, mid, 0.38), baseShare), float3(0.0), float3(1.0));
    float value = cloudForm(field, billow);

    float anvil = (band == 2) ? (tower * smoothstep(0.38, 0.88, h) * 0.34) : 0.0;
    float effCover = clamp(shape.x + anvil * (1.0 - shape.x), 0.0, 0.99);
    float level = cloudForm(coverLevels(levels, effCover), billow);
    float body = value - level;
    if (body <= -0.18) return float2(0.0, ice);

    float worn = 0.5;
    if (detailFade > 0.005) {
        float3 curl = float3(wide.g - 0.5, mid.b - 0.5, wide.r - 0.5) * (0.04 + 0.06 * effStreak);
        float3 dCoord = (float3(plainPos.x, y / effSize, plainPos.y) + curl) * (effSize / DETAIL_REPEAT);
        float3 w1 = details.SampleLevel(dCoord, 0.0).rgb;
        float erode = lerp(1.0 - w1.r, 1.0 - w1.g, 0.35 + 0.35 * effStreak);
        if (microFade > 0.005) {
            float2 r2 = float2(dCoord.x * 0.94 - dCoord.z * 0.34, dCoord.x * 0.34 + dCoord.z * 0.94);
            float3 dCoord2 = float3(r2.x * 2.15, dCoord.y * 2.15, r2.y * 2.15) + float3(0.37, 0.19, 0.61);
            float2 w2 = details.SampleLevel(dCoord2, 0.0).rg;
            float erode2 = 1.0 - lerp(w2.r, w2.g, 0.45);
            erode = lerp(erode, erode * 0.64 + erode2 * 0.36, microFade);
        }
        worn = lerp(0.5, erode, detailFade);
    }

    float crownSculpt = lerp(0.75, 1.38, smoothstep(0.08, 0.82, h));
    body -= (worn - 0.5) * lerp(0.14, 0.30, max(billow, effStreak)) * crownSculpt * lerp(1.0, 0.58, breadth)
          * (1.0 - 0.40 * ice * (1.0 - effStreak));

    float edgeGain = lerp(lerp(1.5, lerp(4.8, 2.1, farFilter), billow), 1.05, effStreak);
    float rawDens = clamp(body / max(1.0 - level, 0.08) * edgeGain, 0.0, 1.0);
    float density = rawDens * smoothstep(0.0, lerp(0.04, 0.16, farFilter), rawDens);
    if (density <= 0.0) return float2(0.0, ice);

    float foot = smoothstep(0.0, lerp(0.28, 0.045, billow), h);
    float crownTop = (band == 2 && tower > 0.35) ? 0.62 : (lerp(0.68, 0.84, billow) - 0.25 * ice * breadth);
    float crown = 1.0 - smoothstep(crownTop, 1.0, h);
    density *= lerp(foot, smoothstep(0.0, 0.10, h), (band > 0) ? tower : 0.0)
             * lerp(crown, 1.0 - smoothstep(0.82, 1.0, h), (band < 2) ? tower : 0.0);
    return float2(density * shape.w, ice);
}

// Fast 2D upper-band shadow optical depth (zero 3D noise fetches) for multi-layer cloud casting.
public float upperBandCast(CloudSky c, Sampler2DArray bands, float3 p, float3 lightDir, int fromBand) {
    float ly = max(lightDir.y, 0.08);
    float castTau = 0.0;
    for (int up = fromBand + 1; up < 3; ++up) {
        float4 r = cloudRange(c, up);
        if (r.z <= 0.0) continue;
        float midY = 0.5 * (r.x + r.y) - c.steerDatum.z;
        float dz = midY - p.y;
        if (dz <= 0.0) continue;
        float3 hit = p + lightDir * min(dz / ly, 45000.0);
        float4 shape = sampleBands(bands, cloudCell(c, hit), up * 2, c.grid.w);
        if (shape.x < 0.02) continue;
        float thick = max(shape.z - shape.y, 0.0);
        castTau += shape.x * shape.w * thick * 0.28 / max(ly, 0.16);
    }
    return min(castTau, 4.5);
}

// Shared supercell mesocyclone swirl & lowered wall-cloud deformation (matched 1:1 in CloudShadow; DREV-027).
public float4 deformWallCloud(float3 pSph, float4 tornadoVortex, int band) {
    float torMag = abs(tornadoVortex.w);
    if (band >= 2 || torMag <= 0.02) return float4(pSph, 0.0);
    float2 toTor = pSph.xz - tornadoVortex.xz;
    float dTor = length(toTor);
    if (dTor >= 6800.0) return float4(pSph, 0.0);
    float swirlFalloff = exp(-dTor / 2400.0) * torMag;
    float torSign = (tornadoVortex.w >= 0.0) ? 1.0 : -1.0;
    float swirlAng = torSign * swirlFalloff * (2.15 + 0.55 * sin(tornadoVortex.y * 0.25));
    float cs = cos(swirlAng);
    float sn = sin(swirlAng);
    float2 rot = float2(toTor.x * cs - toTor.y * sn, toTor.x * sn + toTor.y * cs);
    float wallPull = exp(-dTor / 1500.0) * torMag * ((band == 0) ? 340.0 : 120.0);
    float mesoDark = exp(-dTor / 2200.0) * torMag * ((band == 0) ? 0.48 : 0.22);
    return float4(tornadoVortex.x + rot.x, pSph.y + wallPull, tornadoVortex.z + rot.y, mesoDark);
}
