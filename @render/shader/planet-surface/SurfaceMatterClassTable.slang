// Canonical 4-bit surface matter class identifiers (0..12) synced 1:1 with SurfaceMatterClassConstants.hpp and
// uniform data-driven physical/optical lookup tables evaluated without per-material shader branches.
// References: Kokaly et al. (2017) USGS Spectral Library v7; Wiscombe & Warren (1980); Warren (1982) (docs/credits.md).
#pragma once

static const uint surfaceMatterClassIgneousGranite = 0u;
static const uint surfaceMatterClassSandstoneSedimentary = 1u;
static const uint surfaceMatterClassMaficCrystalline = 2u;
static const uint surfaceMatterClassCarbonateLimestone = 3u;
static const uint surfaceMatterClassShaleFine = 4u;
static const uint surfaceMatterClassEvaporiteSalt = 5u;
static const uint surfaceMatterClassTalusScree = 6u;
static const uint surfaceMatterClassSoilClayLoam = 7u;
static const uint surfaceMatterClassSandAeolian = 8u;
static const uint surfaceMatterClassOrganicTurfMoss = 9u;
static const uint surfaceMatterClassSnowFirn = 10u;
static const uint surfaceMatterClassGlacialBlueIce = 11u;
static const uint surfaceMatterClassMoltenSilicateCrust = 12u;
static const uint surfaceMatterClassCount = 13u;

struct SurfaceMatterOpticalRow {
    float3 primaryLinearAlbedoRgb;
    float3 secondaryLinearAlbedoRgb;
    float primaryRoughness;
    float secondaryRoughness;
    float organicCoverAffinity;
    float granularClastAffinity;
    float cryosphereCoverFlag;
};

// Uniform 13-row table indexed strictly by matterClass (0..12).
static const SurfaceMatterOpticalRow surfaceMatterOpticalTable[surfaceMatterClassCount] = {
    // 0: IgneousGranite
    { float3(0.240, 0.255, 0.275), float3(0.130, 0.140, 0.155), 0.70, 0.78, 0.00, 0.00, 0.0 },
    // 1: SandstoneSedimentary
    { float3(0.420, 0.230, 0.140), float3(0.540, 0.450, 0.310), 0.86, 0.84, 0.00, 0.00, 0.0 },
    // 2: MaficCrystalline
    { float3(0.058, 0.056, 0.055), float3(0.135, 0.105, 0.088), 0.78, 0.86, 0.00, 0.00, 0.0 },
    // 3: CarbonateLimestone
    { float3(0.620, 0.600, 0.540), float3(0.440, 0.450, 0.460), 0.78, 0.82, 0.00, 0.00, 0.0 },
    // 4: ShaleFine
    { float3(0.310, 0.220, 0.190), float3(0.140, 0.145, 0.150), 0.84, 0.84, 0.00, 0.00, 0.0 },
    // 5: EvaporiteSalt
    { float3(0.760, 0.740, 0.700), float3(0.680, 0.655, 0.615), 0.50, 0.58, 0.00, 0.00, 0.0 },
    // 6: TalusScree
    { float3(0.240, 0.220, 0.200), float3(0.240, 0.220, 0.200), 0.88, 0.88, 0.00, 0.65, 0.0 },
    // 7: SoilClayLoam
    { float3(0.095, 0.074, 0.052), float3(0.070, 0.056, 0.032), 0.89, 0.90, 0.16, 0.00, 0.0 },
    // 8: SandAeolian
    { float3(0.540, 0.440, 0.300), float3(0.540, 0.440, 0.300), 0.88, 0.88, 0.00, 0.65, 0.0 },
    // 9: OrganicTurfMoss
    { float3(0.068, 0.128, 0.044), float3(0.048, 0.104, 0.030), 0.92, 0.90, 0.42, 0.00, 0.0 },
    // 10: SnowFirn
    { float3(0.820, 0.850, 0.900), float3(0.840, 0.880, 0.940), 0.52, 0.52, 0.00, 0.00, 1.0 },
    // 11: GlacialBlueIce
    { float3(0.620, 0.740, 0.840), float3(0.260, 0.520, 0.700), 0.42, 0.26, 0.00, 0.00, 1.0 },
    // 12: MoltenSilicateCrust
    { float3(0.068, 0.064, 0.060), float3(0.760, 0.820, 0.880), 0.42, 0.24, 0.00, 0.00, 0.0 },
};

SurfaceMatterOpticalRow lookupSurfaceMatterOpticalRow(uint matterClass) {
    return surfaceMatterOpticalTable[min(matterClass, surfaceMatterClassCount - 1u)];
}

struct SurfelSubstrateOpticalRow {
    float3 primaryLinearAlbedoRgb;
    float3 secondaryLinearAlbedoRgb;
    float3 tertiaryLinearAlbedoRgb;
    float minimumRoughness;
    float maximumRoughness;
};

static const uint surfelOpticalRowFoliageTuft = 0u;
static const uint surfelOpticalRowOrganicCushion = 1u;
static const uint surfelOpticalRowCryosphereDrift = 2u;
static const uint surfelOpticalRowOrganicLitter = 3u;
static const uint surfelOpticalRowCount = 4u;

static const SurfelSubstrateOpticalRow surfelSubstrateOpticalTable[surfelOpticalRowCount] = {
    // 0: Compliant foliage tuft (emerald turf, warm meadow olive, muted sedge)
    { float3(0.048, 0.104, 0.030), float3(0.088, 0.114, 0.038), float3(0.104, 0.082, 0.044), 0.72, 0.90 },
    // 1: Compact bryophyte/cushion (deep moss, sage heather, mineral biofilm tint scale)
    { float3(0.042, 0.092, 0.028), float3(0.084, 0.096, 0.042), float3(0.840, 0.900, 0.780), 0.78, 0.94 },
    // 2: Wind-sculpted snow/firn drift cluster
    { float3(0.840, 0.880, 0.940), float3(0.820, 0.850, 0.900), float3(0.840, 0.880, 0.940), 0.44, 0.62 },
    // 3: Humus litter/needle duff mat
    { float3(0.070, 0.056, 0.032), float3(0.095, 0.074, 0.052), float3(0.070, 0.056, 0.032), 0.82, 0.95 },
};
