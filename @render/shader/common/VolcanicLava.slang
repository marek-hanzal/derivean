module VolcanicLava;

import Common;
import Atmosphere;
import Volcano;

static const uint LavaCorners[4] = {0, 1, 3, 2};
static const uint LavaWalls[4] = {2, 1, 3, 0};

float2 lavaCorner(uint i) {
    uint corner = LavaCorners[i & 3u];
    return float2((corner & 1u) != 0 ? 1.0 : -1.0, (corner & 2u) != 0 ? 1.0 : -1.0);
}

public bool lavaEdgeExposed(uint edge, uint bank, uint sides) {
    uint i = edge >> 1u;
    return (edge & 1u) == 0u ? (bank & (1u << LavaCorners[i])) != 0u : (sides & (1u << LavaWalls[i])) != 0u;
}

// Two points meet at each supported corner. Free corners become a chamfer
// wholly inside the occupied tile, particularly on shallow, isolated tongues.
public float2 lavaBankPoint(uint point, uint bank, float depth) {
    uint i = (point & 7u) >> 1u;
    float fullness = smoothstep(0.10, 3.8, depth);
    float cut = (bank & (1u << LavaCorners[i])) != 0u ? lerp(0.39, 0.25, fullness) : 0.0;
    uint adjacent = i + ((point & 1u) != 0u ? 1u : 3u);
    float spread = bank == 15u ? lerp(0.58, 1.0, fullness) : 1.0;
    return lerp(lavaCorner(i), lavaCorner(adjacent), cut) * spread;
}

public float lavaBankClearance(float2 footprint, uint bank, float depth) {
    float2 p = footprint * 2.0 - 1.0;
    float clearance = 2.0;
    [unroll]
    for (uint i = 0; i < 8; ++i) {
        // An axis-aligned original edge stays continuous across its neighbour.
        if (!lavaEdgeExposed(i, bank, bank == 15u ? 15u : 0u)) continue;
        float2 a = lavaBankPoint(i, bank, depth);
        float2 edge = lavaBankPoint(i + 1u, bank, depth) - a;
        clearance = min(clearance, dot(p - a, normalize(float2(-edge.y, edge.x))));
    }
    return clearance * 0.5;
}

float slabNoise(float3 p) {
    float3 i = floor(p);
    float3 f = frac(p);
    f = f * f * (3.0 - 2.0 * f);
    float a = lerp(groundHash(i), groundHash(i + float3(1, 0, 0)), f.x);
    float b = lerp(groundHash(i + float3(0, 0, 1)), groundHash(i + float3(1, 0, 1)), f.x);
    float c = lerp(groundHash(i + float3(0, 1, 0)), groundHash(i + float3(1, 1, 0)), f.x);
    float d = lerp(groundHash(i + float3(0, 1, 1)), groundHash(i + float3(1, 1, 1)), f.x);
    return lerp(lerp(a, b, f.z), lerp(c, d, f.z), f.y);
}

// Domain-warped broad rafts and streaks follow a common chart across both the
// raised mesh and terrain skin. Local speed can change without rotating them at cell edges.
public float3 lavaRadiance(SkyUniforms sky, float3 p, float3 normal, float3 grain,
                           float temperature, float2 velocity, float time, float pixelSpan,
                           float primordial = 0.0, float3 rock = float3(0.068, 0.049, 0.042)) {
    float2 mean = sky.meltShape.zw;
    float speed = length(mean);
    float2 along = speed > 0.05 && primordial < 0.5 ? mean / speed : float2(0.8046, 0.5938);
    float2 across = float2(along.y, -along.x);
    float scale = lerp(0.028, 0.0019, primordial);
    float drift = min(speed * 0.20, 1.5) + 0.11 * primordial;
    float footprint = pixelSpan * scale;
    float rafts = 0.5;
    float ripples = 0.5;
    float surfaceBand = 0.0;
    if (footprint < 0.48) {
        float3 q = float3(dot(grain.xz, across), grain.y * 0.34, (dot(grain.xz, along) - time * drift) * 0.43) * scale;
        float warp = slabNoise(q * 0.61 + float3(2.7, 4.9, 8.1));
        q.x += (warp - 0.5) * 1.55;
        q.z *= 0.88 + 0.27 * warp;
        rafts = lerp(slabNoise(q), 0.5, smoothstep(0.09, 0.48, footprint));
        float rippleScale = lerp(2.3, 6.9, primordial);
        float rippleFootprint = footprint * (rippleScale / 2.3);
        if (rippleFootprint < 0.19) {
            ripples = lerp(slabNoise(q * rippleScale + float3(0.7, 7.4, 3.3)), 0.5, smoothstep(0.03, 0.19, rippleFootprint));
        }
        // Smaller shear bands are visible on the liquid surface near the player.
        // Fade them by their projected width, before they become subpixel stripes.
        float bandFootprint = footprint * 48.0;
        if (primordial > 0.5 && normal.y > 0.5 && bandFootprint < 0.42) {
            float band = slabNoise(q * float3(48.0, 25.0, 61.0) + float3(3.8, 1.4, 5.9));
            surfaceBand = (band - 0.5) * (1.0 - smoothstep(0.10, 0.42, bandFootprint));
        }
    }
    float heat = smoothstep(730.0, 1420.0, temperature);
    float liquid = smoothstep(1080.0, 1840.0, temperature);
    float vis = smoothstep(lerp(0.30, 0.38, primordial), lerp(0.75, 0.71, primordial),
                           rafts * 0.79 + ripples * 0.21 + (liquid - 0.5) * lerp(0.26, 0.0, primordial));
    float3 darkBasalt = rock * (0.50 + 0.46 * ripples);
    float sunlight = volcanicSunTrans(sky.volcano, p, sky.sunDirAndEclipse.xyz);
    float3 diffuse = darkBasalt * evalFaceLight(sky, normal, 1.0, sunlight) * INV_PI;
    float crest = heat * (0.12 + 0.11 * smoothstep(0.1, 5.0, length(velocity))) * vis;
    float3 hue = lavaHue(temperature);
    float3 glow = hue * lerp(float3(0.76, 0.46, 0.32), float3(1.0), vis);
    float3 mobileGlow = glow * ((0.025 + liquid * 0.20 + vis * (0.80 + heat * 0.74) + crest) * heat);
    float oceanFilm = saturate(vis + 0.46 * surfaceBand);
    float exposedTop = smoothstep(0.17, 0.78, normal.y);
    float3 oceanGlow = float3(1.0, 0.31, 0.033) * (heat * (0.006 + 1.02 * oceanFilm * oceanFilm))
                    * lerp(0.28, 1.0, exposedTop);
    float3 incandescence = lerp(mobileGlow, oceanGlow, primordial);
    return lerp(diffuse + incandescence, float3(0.16), sky.sunDiscAndPlain.w);
}
