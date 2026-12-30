// Data-driven physical surface microstructure parameter table evaluated uniformly across all 11 continuous
// partition-of-unity surface classes carried by ResolvedTerrainMatterInputs (zero per-material shader branches).
// Every row specifies purely physical spatial, topographic, roughness, cavity, glint, and scatter properties.
#pragma once

struct SurfaceMicrostructureParameters {
    // Macro, medium, and fine self-similar fractal relief weights across the 32 m, 5.33 m, 1.33 m, and 0.20 m ladder.
    float macroReliefWeight;
    float mediumReliefWeight;
    float fineReliefWeight;
    // Horizontal sedimentary bedding anisotropy (strictly non-zero on stratified sedimentary & carbonate formations).
    float beddingAnisotropy;
    // Conjugate planar tectonic fracture and joint cleavage sharpness (granite, basalt, jointed sandstone, ice).
    float fractureJointSharpness;
    // Angular clast, crumb, polygon, or organic tuft breakup weight.
    float granularClastWeight;
    // Directional wind-ripple and wind-scoured sastrugi anisotropy weight.
    float directionalRippleWeight;
    // Overall surface-gradient normal perturbation slope scale before analytical Nyquist band-limiting.
    float normalReliefAmplitude;
    // Micro-cavity ambient occlusion darkening depth inside fractures, bedding undercuts, and inter-clast crevices.
    float cavityDarkeningDepth;
    // Micro-roughness breakup half-amplitude around authoritative CPU vertex roughness.
    float roughnessVariationAmplitude;
    // Multiplicative mineral grain contrast half-amplitude preserving authoritative CPU mineralogy chromaticity.
    float albedoContrastAmplitude;
    // Crystalline forward-scatter micro-glint strength under direct sunlight (snow, firn, faceted ice, evaporite).
    float crystalSparkleStrength;
    // Matte grazing organic velvet scatter weight.
    float velvetScatterWeight;
};

// 11 continuous surface-matter rows ordered to match the partition-of-unity lanes in ResolvedTerrainMatterInputs:
// 0: felsic crystalline bedrock, 1: clastic stratified bedrock, 2: mafic fractured bedrock, 3: carbonate layered
// bedrock, 4: evaporite crust, 5: angular talus scree, 6: desiccated soil and clay, 7: aeolian sand,
// 8: organic humus moss and turf, 9: wind-scoured snow and firn, 10: faceted glacial blue ice.
static const SurfaceMicrostructureParameters surfaceMicrostructureTable[11] = {
    // 0: Felsic crystalline bedrock (crisp ink-free angular granite facets + natural mineral grain).
    { 0.90, 0.82, 0.72, 0.00, 0.64, 0.30, 0.00, 0.54, 0.12, 0.11, 0.10, 0.04, 0.00 },
    // 1: Clastic stratified bedrock (crisp sedimentary bedding ledges + clean angular sandstone facets).
    { 0.88, 0.80, 0.70, 0.80, 0.72, 0.28, 0.00, 0.60, 0.12, 0.11, 0.12, 0.02, 0.00 },
    // 2: Mafic fractured bedrock (clean columnar basalt facet relief without comic-book black cell borders).
    { 0.90, 0.86, 0.76, 0.00, 0.92, 0.38, 0.00, 0.68, 0.14, 0.12, 0.11, 0.02, 0.00 },
    // 3: Carbonate layered bedrock (natural limestone bedding + subtle cleavage facets).
    { 0.78, 0.76, 0.68, 0.68, 0.54, 0.24, 0.00, 0.50, 0.11, 0.10, 0.09, 0.00, 0.00 },
    // 4: Evaporite crust (subtle mineral crust grain + crystal sparkle).
    { 0.40, 0.56, 0.64, 0.00, 0.00, 0.48, 0.06, 0.32, 0.09, 0.10, 0.06, 0.24, 0.00 },
    // 5: Angular talus scree (loose angular rock clast facets without black contour pockets).
    { 0.62, 0.84, 0.88, 0.00, 0.55, 0.62, 0.00, 0.52, 0.13, 0.11, 0.09, 0.00, 0.00 },
    // 6: Desiccated soil and clay (soft mineral/organic crumb grain).
    { 0.46, 0.58, 0.66, 0.00, 0.00, 0.42, 0.04, 0.28, 0.09, 0.09, 0.07, 0.00, 0.08 },
    // 7: Aeolian sand (branching wind ripples, fine quartz grain, soft trough shading).
    { 0.34, 0.48, 0.58, 0.00, 0.00, 0.16, 0.82, 0.24, 0.06, 0.08, 0.05, 0.12, 0.00 },
    // 8: Organic humus, moss, and turf (soft matte litter/moss clumps, velvety grazing scatter).
    { 0.44, 0.60, 0.74, 0.00, 0.00, 0.44, 0.00, 0.30, 0.10, 0.08, 0.07, 0.00, 1.00 },
    // 9: Wind-scoured snow and firn (subtle organic sastrugi drifts, sunlit ice-crystal sparkle).
    { 0.44, 0.50, 0.42, 0.00, 0.00, 0.12, 0.56, 0.22, 0.06, 0.08, 0.04, 0.94, 0.00 },
    // 10: Faceted glacial blue ice (clean ablation facets + subtle sparkle).
    { 0.56, 0.66, 0.58, 0.00, 0.35, 0.22, 0.24, 0.38, 0.10, 0.12, 0.06, 0.70, 0.00 },
};

void accumulateMicrostructureRow(uint rowIndex, float weight, inout SurfaceMicrostructureParameters accumulated) {
    const SurfaceMicrostructureParameters row = surfaceMicrostructureTable[rowIndex];
    accumulated.macroReliefWeight += row.macroReliefWeight * weight;
    accumulated.mediumReliefWeight += row.mediumReliefWeight * weight;
    accumulated.fineReliefWeight += row.fineReliefWeight * weight;
    accumulated.beddingAnisotropy += row.beddingAnisotropy * weight;
    accumulated.fractureJointSharpness += row.fractureJointSharpness * weight;
    accumulated.granularClastWeight += row.granularClastWeight * weight;
    accumulated.directionalRippleWeight += row.directionalRippleWeight * weight;
    accumulated.normalReliefAmplitude += row.normalReliefAmplitude * weight;
    accumulated.cavityDarkeningDepth += row.cavityDarkeningDepth * weight;
    accumulated.roughnessVariationAmplitude += row.roughnessVariationAmplitude * weight;
    accumulated.albedoContrastAmplitude += row.albedoContrastAmplitude * weight;
    accumulated.crystalSparkleStrength += row.crystalSparkleStrength * weight;
    accumulated.velvetScatterWeight += row.velvetScatterWeight * weight;
}

SurfaceMicrostructureParameters resolveBlendedSurfaceMicrostructure(
    float4 primarySurfaceWeights, float4 cryosphereAndSandWeights, float4 bedrockLithologyWeights
) {
    const float rawWeights[11] = {
        saturate(bedrockLithologyWeights.x),
        saturate(bedrockLithologyWeights.y),
        saturate(bedrockLithologyWeights.z),
        saturate(bedrockLithologyWeights.w),
        saturate(cryosphereAndSandWeights.w),
        saturate(primarySurfaceWeights.y),
        saturate(primarySurfaceWeights.z),
        saturate(cryosphereAndSandWeights.z),
        saturate(primarySurfaceWeights.w),
        saturate(cryosphereAndSandWeights.x),
        saturate(cryosphereAndSandWeights.y),
    };

    float totalWeight = 0.0;
    [unroll]
    for (uint rowIndex = 0u; rowIndex < 11u; ++rowIndex) {
        totalWeight += rawWeights[rowIndex];
    }

    SurfaceMicrostructureParameters blended = (SurfaceMicrostructureParameters)0;
    if (totalWeight <= 1.0e-5) {
        return surfaceMicrostructureTable[0];
    }
    const float inverseTotalWeight = 1.0 / totalWeight;
    [unroll]
    for (uint rowIndex = 0u; rowIndex < 11u; ++rowIndex) {
        if (rawWeights[rowIndex] > 0.0) {
            accumulateMicrostructureRow(rowIndex, rawWeights[rowIndex] * inverseTotalWeight, blended);
        }
    }
    return blended;
}
