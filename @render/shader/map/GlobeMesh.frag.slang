// Cohesive 1:1 3D orbital globe & 2:1 flat equirectangular map surface fragment shader (477 lines): all 8 analytical lenses (Natural, Sub-Sea/Elev,
// Slope/Mtns, Holes/Ridges TPI, Climate Belts, Crust/Plates, Weather/Radar LIC, Ocean Currents / SST / Sea Ice LIC),
// exact 2-half stacked GlobalWeatherMap decoding, 3-tier contours, graticule, tectonic plates & OVATION aurora.
import Common;

struct GlobeUniforms {
    float4x4 viewProj;
    float4 eye;
    float4 sun;
    float4 right;
    float4 up;
    float4 forward;
    float4 j2000X;
    float4 j2000Y;
    float4 j2000Z;
    float4 auroraDipole;
    float4 auroraParams;
    float4 inspectParams;
    float4 playerEcef;
    float4 weatherParams;
    float4 flatParams;
    float4 flatScale;
};

struct GlobeShockUniforms {
    float4 header;        // x = count (0..12), y = elapsedSec, z = showPulses (0/1), w = 0
    float4 posKind[12];   // xyz = unitDir ECEF, w = ShockKind (0=IMP,1=SUP,2=LIP,3=EQ,4=STRM,5=FLOOD)
    float4 radiusAge[12]; // x = angularRadiusRad, y = phaseOffset, z = strength, w = recency
};

[[vk::binding(0, 3)]] ConstantBuffer<GlobeUniforms> u : register(b0, space3);
[[vk::binding(1, 3)]] ConstantBuffer<GlobeShockUniforms> uShocks : register(b1, space3);
[[vk::binding(0, 2)]] Sampler2D weatherTex : register(t0, space2) : register(s0, space2);

struct FSIn {
    float3 worldPos : TEXCOORD0;
    float3 unitDir  : TEXCOORD1;
    float3 smoothN  : TEXCOORD2;
    float4 colCrust : TEXCOORD3;
    float4 diag     : TEXCOORD4;
    float3 heightWater : TEXCOORD5; // x = bed elevation, y = water head times wet, z = wet [0/1]
    float4 oceanFlow   : TEXCOORD6; // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
    float4 deformation : TEXCOORD7; // compression, extension, dominant shear (% / Myr), melt share
    float2 mapCoord    : TEXCOORD8; // x = relLon from central meridian (rad), y = lat (rad)
};

float3 srgbToLin(float3 c) { return pow(max(c, float3(0.0)), float3(2.2)); }

float contourLine(float value, float stepSize, float widthPx) {
    float fw = max(fwidth(value), stepSize * 0.004);
    float dist = abs(frac(value / stepSize + 0.5) - 0.5) * stepSize;
    return 1.0 - smoothstep(0.0, fw * widthPx, dist);
}

float pcg3(int3 v) {
    uint x = asuint(v.x) * 1664525u + 1013904223u;
    uint y = asuint(v.y) * 1664525u + 1013904223u;
    uint z = asuint(v.z) * 1664525u + 1013904223u;
    x += y * z; y += z * x; z += x * y;
    x ^= x >> 16u; y ^= y >> 16u; z ^= z >> 16u;
    x += y * z;
    return float(x & 0x00ffffffu) * (1.0 / 16777216.0);
}

float noise3(float3 p) {
    int3 i = int3(floor(p));
    float3 f = frac(p);
    float3 s = f * f * f * (f * (f * 6.0 - 15.0) + 10.0);
    float n00 = lerp(pcg3(i + int3(0, 0, 0)), pcg3(i + int3(1, 0, 0)), s.x);
    float n10 = lerp(pcg3(i + int3(0, 1, 0)), pcg3(i + int3(1, 1, 0)), s.x);
    float n01 = lerp(pcg3(i + int3(0, 0, 1)), pcg3(i + int3(1, 0, 1)), s.x);
    float n11 = lerp(pcg3(i + int3(0, 1, 1)), pcg3(i + int3(1, 1, 1)), s.x);
    return lerp(lerp(n00, n10, s.y), lerp(n01, n11, s.y), s.z);
}

float3 rotOctave(float3 p) {
    return float3(
        0.856 * p.x - 0.480 * p.y - 0.192 * p.z,
        0.192 * p.x + 0.640 * p.y - 0.744 * p.z,
        0.480 * p.x + 0.600 * p.y + 0.640 * p.z);
}

[shader("fragment")]
float4 fsMain(FSIn input) : SV_Target0 {
    bool isFlat = u.flatParams.x > 0.5;
    if (isFlat && (abs(input.mapCoord.x) > PI || abs(input.mapCoord.y) > PI * 0.5)) discard;
    bool hasSeaDatum = u.sun.w > -100000.0; // DryWaterLevel
    int lens = int(round(u.inspectParams.x));
    bool showGrid = u.inspectParams.y > 0.5;
    bool flatLit = u.inspectParams.z > 0.5;
    bool hasWeather = u.inspectParams.w > 0.5;

    float elev = input.heightWater.x;
    float wet = input.heightWater.z;
    float waterHead = input.heightWater.y / max(wet, 1e-5);
    float crust = input.colCrust.w;
    float3 inColor = input.colCrust.rgb;

    float aboveSea = elev - u.sun.w;
    float aboveWater = elev - waterHead;
    float waterMask = smoothstep(0.15, 0.85, wet);
    float isWater = aboveWater < 0.0 ? waterMask : 0.0;
    float isDrySub0 = hasSeaDatum ? ((1.0 - isWater) * smoothstep(2.0, -35.0, aboveSea)) : 0.0;
    float slopeDeg = degrees(atan(max(input.diag.x, 0.0)));
    float tpi = input.diag.y;
    float tempC = input.diag.z;
    float precip = input.diag.w;

    float fwTemp = max(fwidth(tempC) * 1.5, 0.45);
    float fwSlope = max(fwidth(slopeDeg) * 1.35, 0.9);
    float fwCrust = max(fwidth(crust) * 1.5, 900.0);

    float3 sphereN = normalize(input.unitDir);
    float3 surfN = normalize(input.smoothN);
    float3 normal = normalize(lerp(sphereN, surfN, lerp(0.92, (lens > 0) ? 0.42 : 0.04, isWater)));

    // Exact 2-half stacked GlobalWeatherMap decoding (top half: cloud/precip/pres/rh, bottom half: u/v/T/vort).
    float wLon = atan2(sphereN.y, sphereN.x);
    float wLat = asin(clamp(sphereN.z, -1.0, 1.0));
    float absLatDeg = abs(degrees(wLat));
    float fwLat = max(fwidth(absLatDeg) * 1.4, 0.14);
    float wU = frac((wLon + PI) / TWO_PI);
    float wV = clamp((PI * 0.5 - wLat) / PI, 0.008, 0.992);
    float4 wTop = hasWeather ? weatherTex.SampleLevel(float2(wU, wV * 0.5), 0.0) : float4(0.0, 0.0, 0.7, 0.4);
    float4 wBot = hasWeather ? weatherTex.SampleLevel(float2(wU, 0.5 + wV * 0.5), 0.0) : float4(0.5, 0.5, 0.6, 0.5);
    float presHpa = 930.0 + wTop.b * 120.0;
    float isobarLine = contourLine(presHpa, 4.0, 1.05);

    float3 toEye = isFlat ? sphereN : normalize(u.eye.xyz - input.worldPos);
    float sunSphere = dot(sphereN, u.sun.xyz);
    float sunSlope = max(dot(normal, u.sun.xyz), 0.0);
    float3 keyDir = normalize(-u.forward.xyz * 0.72 + u.up.xyz * 0.52 - u.right.xyz * 0.45);
    if (isFlat) {
        // Local NW cartographic hillshade on the flat projection so relief reads evenly across all longitudes.
        float3 rEast = float3(-sphereN.y, sphereN.x, 0.0);
        float rEastLen = length(rEast);
        float3 locEast = (rEastLen > 1e-4) ? (rEast / rEastLen) : float3(1.0, 0.0, 0.0);
        float3 locNorth = normalize(cross(sphereN, locEast));
        keyDir = normalize(sphereN * 0.72 + locNorth * 0.45 - locEast * 0.45);
    }
    float reliefHill = max(dot(normal, keyDir), 0.0);

    float dayMask = flatLit ? 1.0 : smoothstep(-0.16, 0.18, sunSphere);
    float twilightBelt = flatLit ? 0.0 : exp(-pow((sunSphere + 0.01) / 0.095, 2.0));
    float diagAmbient = (lens > 0) ? 0.16 : 0.0;
    float dayLight = flatLit
        ? (0.72 + 0.34 * reliefHill)
        : ((0.16 + diagAmbient * 0.4 + 0.92 * lerp(sunSlope, reliefHill, 0.30)) * dayMask);
    float nightLight = flatLit ? 0.0 : ((0.014 + diagAmbient + 0.010 * reliefHill) * (1.0 - dayMask));
    float3 sunTint = (flatLit || lens > 0) ? float3(1.0) : lerp(float3(0.32, 0.48, 0.92), float3(1.0, 0.97, 0.90), dayMask);
    float3 twilightGlow = (lens > 0) ? float3(0.0) : (float3(0.75, 0.16, 0.03) * twilightBelt * 0.18 * lerp(1.0, 0.4, u.up.w));

    float depth = wet > 0.0 ? max(0.0, -aboveWater) : 0.0;
    float shelf = exp(-depth / 340.0);
    float ridge = exp(-depth / 2200.0);
    float trench = smoothstep(3800.0, 6200.0, depth);
    float3 waterColor = lerp(float3(0.0025, 0.016, 0.062), float3(0.010, 0.072, 0.185), ridge);
    waterColor = lerp(waterColor, float3(0.022, 0.165, 0.265), shelf * 0.80);
    waterColor = lerp(waterColor, float3(0.0005, 0.003, 0.016), trench * 0.85);

    float subContinent = smoothstep(5000.0, 18000.0, crust) * isWater;
    float marginDist = abs(crust - 10000.0);
    float marginLine = (1.0 - smoothstep(0.0, fwCrust, marginDist)) * isWater;
    waterColor = lerp(waterColor, float3(0.032, 0.105, 0.118), subContinent * 0.38);
    waterColor = lerp(waterColor, float3(0.24, 0.48, 0.52), marginLine * 0.32);

    float seaIce = saturate(input.oceanFlow.z) * isWater;
    float packIce = 0.0;
    if (seaIce > 0.001) {
        float floeTex = noise3(sphereN * 140.0) * 0.55 + noise3(rotOctave(sphereN) * 320.0) * 0.45;
        float iceField = seaIce + (floeTex - 0.5) * 0.16 * smoothstep(0.08, 0.45, seaIce);
        packIce = smoothstep(0.32, 0.58, iceField) * isWater;
        float iceMargin = (1.0 - smoothstep(0.0, 0.09, abs(iceField - 0.42))) * isWater * smoothstep(0.15, 0.35, seaIce);
        float3 packIceCol = lerp(float3(0.30, 0.49, 0.64), float3(0.66, 0.78, 0.87), smoothstep(0.35, 0.92, seaIce));
        waterColor = lerp(waterColor, packIceCol, packIce * 0.76);
        waterColor = lerp(waterColor, float3(0.74, 0.88, 0.96), iceMargin * 0.35);
    }

    float3 landColor = srgbToLin(inColor);
    float3 baseAlbedo = lerp(landColor, waterColor, isWater);
    float3 diagEmissive = float3(0.0);

    if (lens == 1) {
        float3 seaCol0 = srgbToLin(float3(0.294, 0.082, 0.471));
        float3 seaCol1 = srgbToLin(float3(0.106, 0.212, 0.533));
        float3 seaCol2 = srgbToLin(float3(0.141, 0.659, 0.769));
        float3 basinMag = srgbToLin(float3(0.875, 0.220, 0.659));
        float3 trenchVio = srgbToLin(float3(0.565, 0.220, 1.000));
        float3 seaHypso = lerp(seaCol2, seaCol1, smoothstep(0.0, 2600.0, depth));
        seaHypso = lerp(seaHypso, seaCol0, smoothstep(2600.0, 5600.0, depth));
        float subBasinW = smoothstep(7500.0, 16500.0, crust) * smoothstep(5.0, 75.0, depth);
        float subCanyonW = smoothstep(-35.0, -240.0, tpi) * smoothstep(25.0, 200.0, depth);
        seaHypso = lerp(seaHypso, basinMag, clamp(subBasinW * 0.82 + subCanyonW * 0.45, 0.0, 0.95));
        seaHypso = lerp(seaHypso, trenchVio, smoothstep(4200.0, 6200.0, depth) * 0.75);

        float landH = max(0.0, hasSeaDatum ? aboveSea : elev + 4000.0);
        float3 landHypso = lerp(srgbToLin(float3(0.239, 0.549, 0.275)), srgbToLin(float3(0.478, 0.651, 0.267)), smoothstep(0.0, 650.0, landH));
        landHypso = lerp(landHypso, srgbToLin(float3(0.847, 0.608, 0.220)), smoothstep(650.0, 2100.0, landH));
        landHypso = lerp(landHypso, srgbToLin(float3(0.780, 0.345, 0.196)), smoothstep(2100.0, 4200.0, landH));
        landHypso = lerp(landHypso, srgbToLin(float3(0.957, 0.945, 0.918)), smoothstep(4200.0, 6200.0, landH));
        float3 drySubCol = srgbToLin(float3(1.000, 0.302, 0.141));
        baseAlbedo = lerp(lerp(landHypso, drySubCol, isDrySub0 * 0.90), seaHypso, isWater);

        float zeroRing = exp(-abs(aboveWater) / 26.0) * waterMask;
        diagEmissive += float3(0.20, 0.92, 0.96) * zeroRing * 0.42 * (0.45 + 0.55 * dayMask);
        diagEmissive += float3(1.00, 0.34, 0.12) * isDrySub0 * 0.28 * (0.45 + 0.55 * dayMask);
    } else if (lens == 2) {
        float3 col = lerp(srgbToLin(float3(0.106, 0.141, 0.204)), srgbToLin(float3(0.141, 0.471, 0.447)), smoothstep(0.0, 10.0, slopeDeg));
        col = lerp(col, srgbToLin(float3(0.878, 0.647, 0.157)), smoothstep(10.0, 21.0, slopeDeg));
        col = lerp(col, srgbToLin(float3(0.910, 0.196, 0.196)), smoothstep(21.0, 34.0, slopeDeg));
        col = lerp(col, srgbToLin(float3(1.000, 0.329, 0.784)), smoothstep(34.0, 52.0, slopeDeg));
        col = lerp(col, col * float3(0.32, 0.46, 0.65), isWater * (1.0 - smoothstep(6.0, 18.0, slopeDeg)));
        baseAlbedo = col;
        float mtnLine = 1.0 - smoothstep(0.0, fwSlope, abs(slopeDeg - 18.0));
        float cliffLine = 1.0 - smoothstep(0.0, fwSlope, abs(slopeDeg - 35.0));
        diagEmissive += (float3(0.95, 0.72, 0.18) * mtnLine * 0.18 + float3(1.0, 0.35, 0.85) * cliffLine * 0.30) * (0.4 + 0.6 * dayMask);
    } else if (lens == 3) {
        float3 holeDeep = srgbToLin(float3(0.608, 0.173, 1.000));
        float3 holeMid = srgbToLin(float3(0.094, 0.722, 1.000));
        float3 drySub0 = srgbToLin(float3(1.000, 0.260, 0.120));
        float3 sub0Wet = srgbToLin(float3(0.860, 0.180, 0.580));
        float3 ridgeMid = srgbToLin(float3(0.941, 0.612, 0.141));
        float3 peakHigh = srgbToLin(float3(1.000, 0.949, 0.690));
        float3 tpiLand = lerp(srgbToLin(float3(0.245, 0.255, 0.205)), landColor * 0.62, 0.45);
        float3 tpiSea = lerp(srgbToLin(float3(0.048, 0.088, 0.155)), srgbToLin(float3(0.082, 0.148, 0.220)), shelf * 0.65);
        float3 col = lerp(tpiLand, tpiSea, isWater);
        float negT = saturate(-tpi / 460.0);
        float posT = saturate(tpi / 460.0);
        float relGain = lerp(1.0, 0.48, isWater * smoothstep(200.0, 2000.0, depth));
        col = lerp(col, holeMid, smoothstep(0.05, 0.40, negT) * relGain);
        col = lerp(col, holeDeep, smoothstep(0.40, 0.92, negT) * relGain);
        col = lerp(col, ridgeMid, smoothstep(0.06, 0.46, posT) * relGain);
        col = lerp(col, peakHigh, smoothstep(0.46, 0.95, posT) * relGain);
        float wetShelfCut = isWater * smoothstep(-40.0, -240.0, tpi) * smoothstep(2.0, 120.0, depth) * (1.0 - smoothstep(1200.0, 2800.0, depth));
        col = lerp(col, sub0Wet, wetShelfCut * 0.62);
        col = lerp(col, drySub0, isDrySub0 * 0.90);
        baseAlbedo = col;
        float coastLine = exp(-abs(aboveWater) / 26.0) * waterMask;
        diagEmissive += float3(0.84, 0.94, 0.88) * coastLine * 0.44 * (0.45 + 0.55 * dayMask);
        diagEmissive += float3(0.24, 0.64, 1.00) * smoothstep(0.42, 0.92, negT) * (1.0 - isWater * 0.72) * 0.26 * (0.4 + 0.6 * dayMask);
        diagEmissive += float3(1.00, 0.30, 0.12) * isDrySub0 * 0.42 * (0.45 + 0.55 * dayMask);
    } else if (lens == 4) {
        float3 afCol = srgbToLin(float3(0.039, 0.431, 0.220));
        float3 awCol = srgbToLin(float3(0.235, 0.706, 0.294));
        float3 bwHot = srgbToLin(float3(0.878, 0.353, 0.169));
        float3 bwCld = srgbToLin(float3(0.831, 0.635, 0.416));
        float3 bsCol = srgbToLin(float3(0.910, 0.722, 0.294));
        float3 csCol = srgbToLin(float3(0.761, 0.839, 0.251));
        float3 cfCol = srgbToLin(float3(0.353, 0.722, 0.329));
        float3 dfCol = srgbToLin(float3(0.102, 0.533, 0.588));
        float3 etCol = srgbToLin(float3(0.541, 0.620, 0.769));
        float3 efCol = srgbToLin(float3(0.863, 0.933, 1.000));
        float3 tropCol = lerp(awCol, afCol, smoothstep(1.35, 1.85, precip));
        float subMask = smoothstep(11.5, 13.5, tempC) * (1.0 - smoothstep(17.0, 19.0, tempC)) * (1.0 - smoothstep(0.80, 1.15, precip));
        float3 humid = lerp(efCol, etCol, smoothstep(-9.5, -6.5, tempC));
        humid = lerp(humid, dfCol, smoothstep(-2.0, 0.5, tempC));
        humid = lerp(humid, cfCol, smoothstep(5.0, 7.2, tempC));
        humid = lerp(humid, csCol, subMask);
        humid = lerp(humid, tropCol, smoothstep(17.0, 19.2, tempC));
        float aridThr = max(0.14, 0.22 + tempC * 0.016);
        float nonPolar = smoothstep(-2.5, 0.5, tempC);
        float3 bwCol = lerp(bwCld, bwHot, smoothstep(13.0, 18.0, tempC));
        float steppeW = (1.0 - smoothstep(aridThr * 0.82, aridThr * 1.12, precip)) * nonPolar;
        float desertW = (1.0 - smoothstep(aridThr * 0.42, aridThr * 0.62, precip)) * nonPolar;
        float3 landBelt = lerp(lerp(humid, bsCol, steppeW), bwCol, desertW);
        float3 seaBelt = lerp(lerp(srgbToLin(float3(0.10, 0.17, 0.30)), srgbToLin(float3(0.06, 0.20, 0.34)), smoothstep(0.0, 10.0, tempC)),
                              srgbToLin(float3(0.08, 0.30, 0.40)), smoothstep(14.0, 23.0, tempC));
        seaBelt = lerp(seaBelt, srgbToLin(float3(0.84, 0.92, 0.98)), packIce * 0.88);
        baseAlbedo = lerp(landBelt, seaBelt, isWater);
        float tropicLine = 1.0 - smoothstep(0.0, fwLat, abs(absLatDeg - 23.44));
        float polarLine = 1.0 - smoothstep(0.0, fwLat, abs(absLatDeg - 66.56));
        float freezeLine = 1.0 - smoothstep(0.0, fwTemp, abs(tempC));
        diagEmissive += float3(0.95, 0.98, 1.0) * freezeLine * 0.62 * (0.45 + 0.55 * dayMask);
        diagEmissive += float3(1.0, 0.84, 0.35) * tropicLine * 0.30 * (0.45 + 0.55 * dayMask);
        diagEmissive += float3(0.62, 0.88, 1.0) * polarLine * 0.32 * (0.45 + 0.55 * dayMask);
    } else if (lens == 5) {
        float crustKm = crust * 0.001;
        float3 col = lerp(srgbToLin(float3(0.051, 0.110, 0.220)), srgbToLin(float3(0.133, 0.596, 0.659)), smoothstep(0.0, 9.0, crustKm));
        col = lerp(col, srgbToLin(float3(0.247, 0.486, 0.345)), smoothstep(9.0, 22.0, crustKm));
        col = lerp(col, srgbToLin(float3(0.878, 0.588, 0.165)), smoothstep(22.0, 42.0, crustKm));
        col = lerp(col, srgbToLin(float3(0.949, 0.220, 0.157)), smoothstep(42.0, 62.0, crustKm));
        baseAlbedo = col;
        float shelfEdge = 1.0 - smoothstep(0.0, fwCrust, marginDist);
        diagEmissive += float3(0.45, 0.92, 0.95) * shelfEdge * 0.32 * (0.45 + 0.55 * dayMask);
    } else if (lens == 6) {
        float wCloud = wTop.r;
        float wPrecip = wTop.g;
        float wWindE = (wBot.r - 0.5) * 130.0;
        float wWindN = (wBot.g - 0.5) * 130.0;
        float wSpd = length(float2(wWindE, wWindN));
        float3 col = lerp(baseAlbedo * 0.72, srgbToLin(float3(0.08, 0.11, 0.17)), 0.35);

        float lowW = smoothstep(1010.0, 986.0, presHpa);
        float hurrW = smoothstep(984.0, 950.0, presHpa);
        float highW = smoothstep(1015.0, 1028.0, presHpa);
        col = lerp(col, srgbToLin(float3(0.26, 0.14, 0.52)), lowW * 0.45);
        col = lerp(col, srgbToLin(float3(0.62, 0.10, 0.45)), hurrW * 0.55);
        col = lerp(col, srgbToLin(float3(0.90, 0.72, 0.36)), highW * 0.28);

        float3 rawEast = float3(-sphereN.y, sphereN.x, 0.0);
        float eastLen = length(rawEast);
        float3 eastDir = (eastLen > 1e-4) ? (rawEast / eastLen) : float3(1.0, 0.0, 0.0);
        float3 northDir = normalize(cross(sphereN, eastDir));
        float3 windUnit = (eastDir * wWindE + northDir * wWindN) / max(wSpd, 0.5);

        float cloudCycle = u.auroraParams.w * 0.08;
        float cp0 = frac(cloudCycle);
        float cp1 = frac(cloudCycle + 0.5);
        float cw0 = 1.0 - abs(2.0 * cp0 - 1.0);
        float cw1 = 1.0 - cw0;
        float3 cShift0 = normalize(sphereN - windUnit * (cp0 * 0.045));
        float3 cShift1 = normalize(sphereN - windUnit * (cp1 * 0.045));
        float cN0 = (noise3(cShift0 * 18.0) - 0.5) * 0.24 + (noise3(rotOctave(cShift0) * 44.0) - 0.5) * 0.13;
        float cN1 = (noise3(cShift1 * 18.0 + float3(5.3, 11.7, 3.1)) - 0.5) * 0.24
                  + (noise3(rotOctave(cShift1) * 44.0 + float3(9.1, 4.7, 13.3)) - 0.5) * 0.13;
        float cloudMask = smoothstep(0.08, 0.88, wCloud + (cN0 * cw0 + cN1 * cw1) * smoothstep(0.04, 0.25, wCloud));
        col = lerp(col, srgbToLin(float3(0.90, 0.94, 0.99)), cloudMask * 0.62);

        float wRh = wTop.a;
        float wTempC = (wBot.b * 90.0 - 45.0) * u.weatherParams.x;
        float dustRadar = (1.0 - isWater) * smoothstep(0.52, 0.28, wRh) * smoothstep(3.4, 9.5, wSpd) * smoothstep(2.0, 12.0, wTempC) * (1.0 - smoothstep(0.05, 0.25, wPrecip));
        col = lerp(col, srgbToLin(float3(0.86, 0.50, 0.18)), dustRadar * 0.65);

        float rainCore = smoothstep(0.05, 0.72, wPrecip);
        float snowFrac = 1.0 - smoothstep(-1.5, 2.0, wTempC);
        float3 rainCol = lerp(srgbToLin(float3(0.14, 0.84, 1.00)), srgbToLin(float3(0.24, 0.92, 0.42)), smoothstep(0.08, 0.28, wPrecip));
        rainCol = lerp(rainCol, srgbToLin(float3(1.00, 0.78, 0.14)), smoothstep(0.28, 0.54, wPrecip));
        rainCol = lerp(rainCol, srgbToLin(float3(1.00, 0.18, 0.68)), smoothstep(0.54, 0.84, wPrecip));
        float3 snowCol = lerp(srgbToLin(float3(0.62, 0.86, 1.00)), srgbToLin(float3(0.88, 0.96, 1.00)), smoothstep(0.08, 0.38, wPrecip));
        snowCol = lerp(snowCol, srgbToLin(float3(0.72, 0.78, 1.00)), smoothstep(0.38, 0.78, wPrecip));
        float3 radarCol = lerp(rainCol, snowCol, snowFrac);
        col = lerp(col, radarCol, rainCore * 0.92);

        float stormCore = smoothstep(0.34, 0.70, wPrecip) * smoothstep(3.0, 14.0, wTempC);
        float boltSpark = pow(max(noise3(sphereN * 36.0 + float3(floor(u.auroraParams.w * 4.0) * 1.37)), 0.0), 4.5) * stormCore;

        // 11-tap dual-phase spherical LIC wind filaments.
        float flowCycle = u.auroraParams.w * 0.28;
        float p0 = frac(flowCycle), p1 = frac(flowCycle + 0.5);
        float w0 = 1.0 - abs(2.0 * p0 - 1.0), w1 = 1.0 - w0;
        float advGain = clamp(wSpd * 0.0026, 0.010, 0.052);
        float lic0 = 0.0, lic1 = 0.0;
        for (int s = -5; s <= 5; ++s) {
            float3 baseP = normalize(sphereN + windUnit * (float(s) * 0.0036));
            lic0 += noise3(normalize(baseP - windUnit * (p0 * advGain)) * 128.0);
            lic1 += noise3(normalize(baseP - windUnit * (p1 * advGain)) * 128.0 + float3(7.3, 13.1, 5.7));
        }
        float windStreak = (smoothstep(0.555, 0.665, lic0 / 11.0) * w0 + smoothstep(0.555, 0.665, lic1 / 11.0) * w1) * smoothstep(2.5, 16.0, wSpd);
        baseAlbedo = col;
        float3 isoCol = lerp(float3(0.42, 0.72, 1.0), float3(1.0, 0.80, 0.42), highW);
        diagEmissive += isoCol * isobarLine * 0.24 * (0.55 + 0.45 * dayMask);
        diagEmissive += float3(0.55, 0.92, 1.0) * (windStreak * 0.44) * (0.55 + 0.45 * dayMask);
        diagEmissive += radarCol * rainCore * 0.56 * (0.72 + 0.28 * dayMask);
        diagEmissive += float3(0.95, 0.62, 0.22) * dustRadar * 0.28 * (0.55 + 0.45 * dayMask);
        diagEmissive += float3(0.88, 0.94, 1.0) * boltSpark * 1.65;
    } else if (lens == 7) {
        // Ocean Currents, Sea Surface Temperature, Coastal Upwelling & Polar Sea Ice lens.
        float curE = input.oceanFlow.x;
        float curN = input.oceanFlow.y;
        float upwMDay = input.oceanFlow.w;
        float curSpd = length(float2(curE, curN));

        // Coupled SST thermal palette (-2°C indigo -> 5°C blue -> 13°C teal -> 21°C gold -> 29°C coral).
        float3 sstCol = lerp(srgbToLin(float3(0.11, 0.13, 0.42)), srgbToLin(float3(0.08, 0.36, 0.78)), smoothstep(-2.0, 5.0, tempC));
        sstCol = lerp(sstCol, srgbToLin(float3(0.06, 0.68, 0.64)), smoothstep(5.0, 13.0, tempC));
        sstCol = lerp(sstCol, srgbToLin(float3(0.92, 0.78, 0.20)), smoothstep(13.0, 21.0, tempC));
        sstCol = lerp(sstCol, srgbToLin(float3(0.96, 0.34, 0.18)), smoothstep(21.0, 29.0, tempC));

        // Nutrient-rich Ekman upwelling blooms along eastern margins & equator.
        float upwMask = smoothstep(0.06, 0.55, upwMDay) * isWater * (1.0 - packIce);
        sstCol = lerp(sstCol, srgbToLin(float3(0.14, 0.96, 0.88)), upwMask * 0.55);

        // Crisp sea-ice pack overlay and ice-edge contour.
        sstCol = lerp(sstCol, srgbToLin(float3(0.86, 0.93, 0.99)), packIce * 0.92);
        float fwIce = max(fwidth(seaIce) * 1.5, 0.06);
        float iceEdge = (1.0 - smoothstep(0.0, fwIce, abs(seaIce - 0.18))) * isWater;

        float3 darkLand = lerp(srgbToLin(float3(0.08, 0.09, 0.11)), landColor * 0.42, 0.42);
        baseAlbedo = lerp(darkLand, sstCol, isWater);

        // 11-tap dual-phase spherical LIC ocean-current filaments (western boundary jets & subtropical gyres).
        float3 rawEast = float3(-sphereN.y, sphereN.x, 0.0);
        float eastLen = length(rawEast);
        float3 eastDir = (eastLen > 1e-4) ? (rawEast / eastLen) : float3(1.0, 0.0, 0.0);
        float3 northDir = normalize(cross(sphereN, eastDir));
        float3 curUnit = (eastDir * curE + northDir * curN) / max(curSpd, 0.02);

        float curCycle = u.auroraParams.w * 0.18;
        float cp0 = frac(curCycle), cp1 = frac(curCycle + 0.5);
        float cw0 = 1.0 - abs(2.0 * cp0 - 1.0), cw1 = 1.0 - cw0;
        float advGain = clamp(curSpd * 0.042, 0.008, 0.046);
        float lic0 = 0.0, lic1 = 0.0;
        for (int s = -5; s <= 5; ++s) {
            float3 baseP = normalize(sphereN + curUnit * (float(s) * 0.0032));
            lic0 += noise3(normalize(baseP - curUnit * (cp0 * advGain)) * 136.0);
            lic1 += noise3(normalize(baseP - curUnit * (cp1 * advGain)) * 136.0 + float3(5.9, 11.3, 4.1));
        }
        float curStreak = (smoothstep(0.550, 0.660, lic0 / 11.0) * cw0 + smoothstep(0.550, 0.660, lic1 / 11.0) * cw1)
                        * smoothstep(0.04, 0.42, curSpd) * isWater * (1.0 - packIce * 0.78);
        float3 curTint = lerp(float3(0.58, 0.94, 1.0), float3(1.0, 0.96, 0.78), smoothstep(0.25, 0.95, curSpd));
        diagEmissive += curTint * curStreak * 0.52 * (0.55 + 0.45 * dayMask);
        diagEmissive += float3(0.18, 0.96, 0.88) * upwMask * 0.24 * (0.55 + 0.45 * dayMask);
        diagEmissive += float3(0.76, 0.94, 1.0) * iceEdge * 0.45 * (0.55 + 0.45 * dayMask);
    }

    float magmaHeat = pow(saturate(input.deformation.w), 1.7) * (1.0 - isWater);
    float3 magmaGlow = float3(1.65, 0.22, 0.015) * magmaHeat * (0.75 + 0.55 * inColor.r) * ((lens == 0 || !hasSeaDatum) ? 1.0 : 0.0);

    float fresnel = isFlat ? 0.0 : pow(saturate(1.0 - dot(sphereN, toEye)), 3.2);
    float3 earthRim = lerp(float3(0.012, 0.038, 0.14), float3(0.06, 0.28, 0.95), dayMask) + float3(0.75, 0.16, 0.03) * twilightBelt * 0.40;
    float3 rim = lerp(earthRim, float3(0.92, 0.16, 0.02), u.up.w) * fresnel * (0.14 + 0.72 * dayMask + 0.28 * twilightBelt) * ((lens == 0 && !flatLit) ? 1.0 : 0.32);

    float camAlt = isFlat ? (1.6 / max(u.flatScale.z, 1.0)) : max(length(u.eye.xyz) - 1.0, 0.01);
    float fineZoom = 1.0 - smoothstep(0.14, 0.48, camAlt);
    float midZoom = 1.0 - smoothstep(0.55, 1.40, camAlt);
    float landMask = 1.0 - isWater;
    float gridMult = showGrid ? 1.0 : 0.0;
    float landFine = contourLine(elev, 100.0, 0.85) * landMask * fineZoom * (hasSeaDatum ? 1.0 : 0.4) * gridMult;
    float landMid = contourLine(elev, 250.0, 0.95) * landMask * midZoom * (hasSeaDatum ? 1.0 : 0.5) * gridMult;
    float landMajor = contourLine(elev, 1000.0, 1.25) * landMask * gridMult;
    float seaFine = contourLine(depth, 500.0, 0.85) * isWater * fineZoom * gridMult;
    float seaIsobath = contourLine(depth, 1500.0, 1.0) * isWater * gridMult;

    float3 rates = max(input.deformation.xyz, float3(0.0));
    float strength = max(rates.x, max(rates.y, rates.z));
    float plateLine = smoothstep(0.12, 1.8, strength) * u.j2000Z.w;
    float3 plateCol = (rates.x * float3(0.88, 0.07, 0.04) + rates.y * float3(0.92, 0.56, 0.05)
                       + rates.z * float3(0.16, 0.68, 0.92)) / max(rates.x + rates.y + rates.z, 1e-6);

    float latDeg = degrees(wLat);
    float lonDeg = degrees(wLon);
    float lonShift = degrees(atan2(-sphereN.y, -sphereN.x));
    float latStep = abs(frac(latDeg / 15.0 + 0.5) - 0.5) * 15.0;
    float lonStep = abs(frac(lonDeg / 15.0 + 0.5) - 0.5) * 15.0;
    float latFw = max(0.08, fwidth(latDeg) * 1.2);
    float lonFw = max(0.08, min(fwidth(lonDeg), fwidth(lonShift)) * 1.2);
    float latLine = 1.0 - smoothstep(0.0, latFw, latStep);
    float lonLine = 1.0 - smoothstep(0.0, lonFw, lonStep);
    float majorEq = 1.0 - smoothstep(0.0, max(0.12, fwidth(latDeg) * 1.6), abs(latDeg));
    float primeMeridian = (1.0 - smoothstep(0.0, max(0.14, lonFw * 1.35), abs(lonDeg))) * gridMult;
    float dateLine = (1.0 - smoothstep(0.0, max(0.14, lonFw * 1.35), abs(lonShift))) * gridMult;
    float gridAlpha = max(max(latLine, lonLine) * 0.10, majorEq * 0.18) * gridMult;
    float shore = exp(-abs(aboveWater) / 40.0) * waterMask * ((lens == 0) ? 0.22 : 0.26);

    // OVATION Prime auroral ovals on the night hemisphere (Natural lit mode).
    float3 auroraGlow = float3(0.0);
    if (u.auroraParams.y > 0.001 && lens == 0 && !flatLit) {
        float3 magDipole = u.auroraDipole.xyz;
        float magLat = abs(asin(clamp(dot(sphereN, magDipole), -1.0, 1.0)));
        float3 rawNoon = u.sun.xyz - magDipole * dot(u.sun.xyz, magDipole);
        float3 noonDir = rawNoon / max(length(rawNoon), 1e-4);
        float3 magHoriz = sphereN - magDipole * dot(sphereN, magDipole);
        float3 magUnit = magHoriz / max(length(magHoriz), 1e-4);
        float midnight = -dot(magUnit, noonDir);
        float targetLat = u.auroraDipole.w - 0.061 * midnight;
        float dLat = (magLat - targetLat) / max(u.auroraParams.x, 0.025);
        float magLon = atan2(dot(magUnit, cross(magDipole, noonDir)), dot(magUnit, noonDir));
        float shimmer = 0.65 + 0.35 * sin(magLon * 11.0 + u.auroraParams.w * 0.55 + sin(magLon * 5.0 - u.auroraParams.w * 0.3) * 1.6);
        float mltGain = 0.38 + 0.92 * saturate(midnight * 0.5 + 0.5);
        float ovalMask = exp(-dLat * dLat) * (1.0 - smoothstep(-0.18, 0.06, sunSphere)) * mltGain * shimmer;
        float3 auroraCol = lerp(float3(0.08, 0.18, 0.95), float3(0.03, 0.88, 0.20), u.auroraParams.z)
                         + float3(0.55, 0.02, 0.05) * smoothstep(0.6, 1.6, abs(dLat)) * 0.35;
        auroraGlow = auroraCol * ovalMask * saturate(u.auroraParams.y * 0.38);
    }

    float3 rgb = baseAlbedo * ((dayLight + nightLight) * sunTint + twilightGlow) + magmaGlow + auroraGlow + diagEmissive + rim;
    float dayVis = 0.35 + 0.65 * dayMask;
    rgb = lerp(rgb, float3(0.012, 0.010, 0.008), landFine * 0.22 * dayVis);
    rgb = lerp(rgb, float3(0.008, 0.007, 0.006), landMid * 0.32 * dayVis);
    rgb = lerp(rgb, float3(0.003, 0.003, 0.003), landMajor * 0.52 * dayVis);
    rgb = lerp(rgb, float3(0.06, 0.20, 0.42), max(seaFine * 0.14, seaIsobath * 0.22) * dayVis);
    rgb = lerp(rgb, float3(0.68, 0.64, 0.48), shore * (0.28 + 0.72 * dayMask));
    rgb = lerp(rgb, plateCol, plateLine * ((lens == 5) ? 0.94 : 0.82) * (0.48 + 0.52 * dayMask));
    rgb = lerp(rgb, float3(0.58, 0.68, 0.86), gridAlpha * (0.42 + 0.58 * dayMask));
    rgb = lerp(rgb, float3(0.95, 0.80, 0.42), primeMeridian * 0.34 * (0.45 + 0.55 * dayMask));
    rgb = lerp(rgb, float3(0.92, 0.52, 0.58), dateLine * 0.30 * (0.45 + 0.55 * dayMask));

    // Crisp expanding Deep-Time shock pulse rings & beacons on the 3D evolving genesis globe and flat map.
    if (uShocks.header.z > 0.5) {
        int shockCount = min(int(round(uShocks.header.x)), 12);
        for (int i = 0; i < shockCount; ++i) {
            float4 pk = uShocks.posKind[i];
            float4 ra = uShocks.radiusAge[i];
            float ang = acos(clamp(dot(sphereN, pk.xyz), -1.0, 1.0));
            float baseRad = clamp(max(ra.x, camAlt * 0.015), 0.010, 0.14);
            float ringW = clamp(max(baseRad * 0.18, camAlt * 0.0042), 0.0022, 0.016);
            if (ang > baseRad * 2.6 + ringW * 3.0) continue;
            float cycle = frac(uShocks.header.y * 0.38 + ra.y);
            float ringR = baseRad * (0.35 + 1.95 * cycle);
            float pulseFade = (1.0 - cycle) * (1.0 - cycle) * ra.z;
            float waveRing = exp(-pow((ang - ringR) / ringW, 2.0)) * pulseFade;
            float staticRim = exp(-pow((ang - baseRad * 0.65) / (ringW * 0.72), 2.0)) * (0.35 + 0.40 * ra.w);
            float coreDot = (1.0 - smoothstep(ringW * 0.55, ringW * 1.25, ang)) * (0.55 + 0.45 * ra.w);
            int sk = int(round(pk.w));
            float3 sCol = float3(0.28, 0.90, 1.00);
            if (sk == 1) sCol = float3(1.00, 0.30, 0.09);
            else if (sk == 2) sCol = float3(1.00, 0.58, 0.12);
            else if (sk == 3) sCol = float3(1.00, 0.82, 0.16);
            else if (sk == 4) sCol = float3(0.72, 0.42, 1.00);
            else if (sk == 5) sCol = float3(0.16, 0.78, 1.00);
            float halo = saturate(waveRing * 0.95 + staticRim * 0.65 + coreDot * 0.90);
            rgb = lerp(rgb, sCol * 1.15, halo * 0.82) + sCol * (waveRing * 0.55 + coreDot * 0.35);
        }
    }

    // Crisp player location beacon on the globe surface.
    if (u.playerEcef.w > 0.5) {
        float ang = acos(clamp(dot(sphereN, u.playerEcef.xyz), -1.0, 1.0));
        float pinScale = clamp(camAlt * 0.012, 0.004, 0.022);
        float ring = exp(-pow((ang - pinScale * 1.45) / (pinScale * 0.35), 2.0));
        float dotCore = 1.0 - smoothstep(pinScale * 0.45, pinScale * 0.82, ang);
        rgb = lerp(rgb, float3(0.08, 0.12, 0.18), smoothstep(pinScale * 2.1, pinScale * 1.5, ang) * 0.55);
        rgb = lerp(rgb, float3(0.32, 0.88, 1.00), saturate(ring + dotCore));
    }

    rgb = rgb / (float3(1.0) + rgb * 0.28);
    return float4(pow(max(rgb, float3(0.0)), float3(1.0 / 2.2)), 1.0);
}
