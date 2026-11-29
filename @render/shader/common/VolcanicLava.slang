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

// 3-octave 3D fBM for jagged organic basaltic crust & non-periodic molten channels.
float lavaFbm(float3 p) {
    float v = 0.0;
    float a = 0.54;
    v += a * slabNoise(p);
    p = p * 2.09 + float3(13.1, 7.7, 19.3); a *= 0.48;
    v += a * slabNoise(p);
    p = p * 2.04 + float3(5.3, 17.9, 11.1); a *= 0.48;
    v += a * slabNoise(p);
    return v / 0.923;
}

// Physically shaded incandescent basaltic lava & Hadean magma field:
// Multi-scale domain-warped dark basalt crust slabs broken by organic molten pools and
// tapering, broken incandescent fissures (Planck/Wien blackbody spectrum, NIST SP 250-43).
public float3 lavaRadiance(SkyUniforms sky, float3 p, float3 normal, float3 grain,
                           float temperature, float2 velocity, float time, float pixelSpan,
                           float3 eyePos,
                           float primordial = 0.0, float3 rock = float3(0.068, 0.049, 0.042)) {
    float2 mean = sky.meltShape.zw;
    float speed = length(mean);
    float2 along = speed > 0.05 && primordial < 0.5 ? mean / speed : float2(0.8046, 0.5938);
    float2 across = float2(along.y, -along.x);

    // 3D world-space chart aligned with flow; gentle vertical scale (0.14) keeps fissures continuous across sloped voxel steps.
    float drift = lerp(min(speed * 0.24, 1.6), 0.08, primordial);
    float3 chart = float3(dot(grain.xz, across), grain.y * 0.14, dot(grain.xz, along) - time * drift);

    // 0. Continental/vista magma rivers & thick dark crust islands (~220 m primordial / ~48 m mobile)
    //    so distant hillsides stay predominantly dark volcanic crust threaded by glowing magma streams.
    float vistaScale = lerp(0.020, 0.0042, primordial);
    float vistaFade = 1.0 - smoothstep(0.10, 0.36, pixelSpan * vistaScale);
    float vistaField = 0.5;
    if (vistaFade > 0.01) {
        float3 vp = chart * vistaScale;
        float vw = slabNoise(vp * 0.75 + float3(4.1, 1.9, 7.3));
        vistaField = lerp(0.5, lavaFbm(vp + float3(vw - 0.5, 0.0, 0.5 - vw) * 1.4), vistaFade);
    }

    // 1. Macro convection pools & domain warp (~45 m primordial / ~12 m mobile).
    float macroScale = lerp(0.080, 0.022, primordial);
    float macroFade = 1.0 - smoothstep(0.08, 0.30, pixelSpan * macroScale);
    float macroField = 0.5;
    float3 warp = float3(0.0);
    if (macroFade > 0.01) {
        float3 mp = chart * macroScale;
        float wx = slabNoise(mp + float3(1.7, 9.2, 4.3));
        float wz = slabNoise(mp + float3(5.1, 14.4, 3.9));
        warp = float3(wx - 0.5, 0.0, wz - 0.5) * 2.4;
        macroField = lerp(0.5, lavaFbm(mp * 1.2 + warp * 0.65), macroFade);
    }

    // 2. Jagged broken incandescent fissures & torn crust seams (~11 m primordial / ~3.2 m mobile).
    //    Uses multi-octave fBM zero-crossings gated by an independent break mask so cracks pinch,
    //    branch, and taper naturally instead of forming uniform closed contour loops.
    float crackScale = lerp(0.32, 0.095, primordial);
    float crackFade = 1.0 - smoothstep(0.04, 0.22, pixelSpan * crackScale);
    float fissures = 0.0;
    float crustTone = 0.5;
    if (crackFade > 0.01) {
        float3 cp = chart * crackScale + warp * 1.15;
        float n1 = lavaFbm(cp);
        float n2 = lavaFbm(cp * 1.75 + float3(6.4, 3.1, 9.8));
        float breakMask = smoothstep(0.30, 0.72, slabNoise(cp * 0.65 + float3(15.2, 4.8, 9.1)));
        float breakMask2 = smoothstep(0.28, 0.70, slabNoise(cp * 0.90 + float3(3.7, 19.4, 2.3)));
        float r1 = 1.0 - abs(n1 * 2.0 - 1.0);
        float r2 = 1.0 - abs(n2 * 2.0 - 1.0);
        // Wider glowing breaks inside hot convection zones; thin fading crimson cracks on colder slabs.
        float sharpness = lerp(9.5, 3.6, smoothstep(0.38, 0.76, macroField));
        float c1 = pow(saturate(r1), sharpness) * breakMask;
        float c2 = pow(saturate(r2), sharpness + 2.0) * breakMask2 * 0.75;
        fissures = max(c1, c2) * crackFade;
        crustTone = lerp(0.5, 0.6 * n1 + 0.4 * n2, crackFade);
    }

    // 3. Fine ropy pahoehoe folds & incandescent hairline embers (~2.4 m primordial / ~0.9 m mobile).
    float fineScale = lerp(1.10, 0.38, primordial);
    float fineFade = 1.0 - smoothstep(0.04, 0.20, pixelSpan * fineScale);
    float microEmber = 0.0;
    float ropy = 0.5;
    if (fineFade > 0.01) {
        float3 fp = chart * fineScale + warp * 1.9;
        float fA = slabNoise(fp);
        float fB = slabNoise(fp * 2.2 + float3(2.9, 11.7, 5.4));
        float ridgeF = 1.0 - abs(fA * 2.0 - 1.0);
        microEmber = pow(saturate(ridgeF), 8.0) * smoothstep(0.46, 0.80, fB) * fineFade;
        ropy = lerp(0.5, 0.55 * fA + 0.45 * fB, fineFade);
    }

    float heat = smoothstep(740.0, 1400.0, temperature);
    float liquid = smoothstep(1080.0, 1780.0, temperature);
    float flowBoost = smoothstep(0.20, 4.5, length(velocity)) * (1.0 - primordial);

    // Broad organic molten pools & magma channels (combine vista rivers + macro convection pools).
    float poolDriver = vistaField * 0.48 + macroField * 0.52 + (liquid - 0.5) * 0.14;
    float moltenPool = smoothstep(0.54, 0.78, poolDriver) * (0.60 + 0.40 * ropy);

    // Distant LOD average stays dark charred crust (~80%) with glowing embers only along vista magma rivers.
    float farAvg = (1.0 - crackFade) * smoothstep(0.48, 0.76, vistaField) * 0.38;

    // Final molten exposure [0..1]: dark crust dominates; pools glow deep crimson->orange; torn cores flare gold.
    float aperture = saturate(max(max(fissures, microEmber * 0.75), moltenPool * 0.92) + farAvg + flowBoost * 0.24);

    // Map aperture to physical temperature (K): mobile lava cools genuinely to deep cherry red;
    // primordial Hadean magma oceans keep hot convective cores (~1500 K) beneath dark crust plates.
    float crustTemp = lerp(500.0, 740.0, heat * (0.4 + 0.6 * crustTone));
    float peakTemp = clamp(max(temperature, primordial * 1500.0), 720.0, 1580.0);
    float hotCurve = pow(aperture, 1.45);
    float localTemp = lerp(crustTemp, peakTemp, hotCurve);

    // Deep charcoal-black glassy basalt crust subtly tinted by parent rock composition.
    float3 baseCrust = lerp(float3(0.022, 0.020, 0.020), rock * 0.24, 0.20);
    float3 basaltAlbedo = baseCrust * (0.50 + 0.55 * crustTone + 0.35 * ropy);
    float sunlight = volcanicSunTrans(sky.volcano, p, sky.sunDirAndEclipse.xyz);
    // Soften normal lighting contrast on dark basalt crust so steep voxel stairs blend smoothly into cliffs.
    float3 softNormal = normalize(lerp(normal, float3(0.0, 1.0, 0.0), 0.30));
    float3 diffuse = basaltAlbedo * evalFaceLight(sky, softNormal, 1.0, sunlight) * INV_PI;

    // Subtle glassy pahoehoe Fresnel sheen (attenuated on vertical step edges) + crimson glow cast onto crust edges.
    float3 toEyeVec = eyePos - p;
    float eyeDist = length(toEyeVec);
    float3 toEye = eyeDist > 1e-4 ? toEyeVec / eyeDist : float3(0.0, 1.0, 0.0);
    float ndv = saturate(dot(softNormal, toEye));
    float fresnel = (0.03 + 0.97 * pow(1.0 - ndv, 5.0)) * smoothstep(0.10, 0.65, abs(normal.y));
    float3 reflDir = reflect(-toEye, softNormal);
    float3 skySpec = evalSkyRadiance(sky, normalize(float3(reflDir.x, max(reflDir.y, 0.04), reflDir.z)))
                   * (fresnel * (0.14 + 0.14 * ropy));
    float3 emberBounce = float3(0.28, 0.026, 0.002) * (heat * smoothstep(0.03, 0.42, aperture + 0.18 * moltenPool) * (1.0 - aperture) * 0.70);

    // Physical Wien/Planck HDR blackbody incandescence.
    float pulse = 0.94 + 0.06 * sin(time * 1.1 + macroField * 6.28318 + crustTone * 4.0);
    float3 incandescence = lavaBlackbody(localTemp) * (heat * smoothstep(0.025, 0.68, aperture) * pulse);

    float3 surfaceCol = (diffuse + skySpec + emberBounce) * (1.0 - 0.88 * smoothstep(0.22, 0.72, aperture)) + incandescence;
    return lerp(surfaceCol, float3(0.16), sky.sunDiscAndPlain.w);
}
