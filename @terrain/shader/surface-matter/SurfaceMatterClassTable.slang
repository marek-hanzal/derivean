// Canonical 5-bit surface matter class identifiers (0..27, <= 31) synced 1:1 with SurfaceMatterClassConstants.hpp and
// uniform data-driven physical/optical lookup tables evaluated without per-material shader branches.
// References: Kokaly et al. (2017) USGS Spectral Library v7; Wiscombe & Warren (1980); Warren (1982);
// Burley (2012); Karis (2013); Johnson & Christy (1972) (docs/credits.md).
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
static const uint surfaceMatterClassMetamorphicGneiss = 13u;
static const uint surfaceMatterClassMetamorphicMarble = 14u;
static const uint surfaceMatterClassMetamorphicQuartzite = 15u;
static const uint surfaceMatterClassDarkSlate = 16u;
static const uint surfaceMatterClassPeatHumus = 17u;
static const uint surfaceMatterClassCarbonaceousCoalSeam = 18u;
static const uint surfaceMatterClassFerruginousLaterite = 19u;
static const uint surfaceMatterClassIronOxideHematite = 20u;
static const uint surfaceMatterClassCrystallineQuartzVein = 21u;
static const uint surfaceMatterClassCopperSulfideOre = 22u;
static const uint surfaceMatterClassNativeMetalQuartzVein = 23u;
static const uint surfaceMatterClassRiverCobbleGravel = 24u;
static const uint surfaceMatterClassChalkTravertine = 25u;
static const uint surfaceMatterClassVolcanicTuffScoria = 26u;
static const uint surfaceMatterClassDesiccatedClayCrust = 27u;
static const uint surfaceMatterClassCount = 28u;
static const uint surfaceMatterClassBitMask = 0x1Fu;

struct SurfaceMatterOpticalRow {
    float3 primaryLinearAlbedoRgb;
    float3 secondaryLinearAlbedoRgb;
    float primaryRoughness;
    float secondaryRoughness;
    float metallic;
    float organicCoverAffinity;
    float granularClastAffinity;
    float cryosphereCoverFlag;
    uint fallbackMicrostructureLane;
};

// Uniform 28-row table indexed strictly by matterClass (0..27) without per-material branches.
static const SurfaceMatterOpticalRow surfaceMatterOpticalTable[surfaceMatterClassCount] = {
    // 0: IgneousGranite
    { float3(0.240, 0.255, 0.275), float3(0.130, 0.140, 0.155), 0.70, 0.78, 0.00, 0.00, 0.00, 0.0, 0u },
    // 1: SandstoneSedimentary
    { float3(0.420, 0.230, 0.140), float3(0.540, 0.450, 0.310), 0.86, 0.84, 0.00, 0.00, 0.00, 0.0, 1u },
    // 2: MaficCrystalline
    { float3(0.058, 0.056, 0.055), float3(0.135, 0.105, 0.088), 0.78, 0.86, 0.00, 0.00, 0.00, 0.0, 2u },
    // 3: CarbonateLimestone
    { float3(0.620, 0.600, 0.540), float3(0.440, 0.450, 0.460), 0.78, 0.82, 0.00, 0.00, 0.00, 0.0, 3u },
    // 4: ShaleFine
    { float3(0.310, 0.220, 0.190), float3(0.140, 0.145, 0.150), 0.84, 0.84, 0.00, 0.00, 0.00, 0.0, 1u },
    // 5: EvaporiteSalt
    { float3(0.760, 0.740, 0.700), float3(0.680, 0.655, 0.615), 0.50, 0.58, 0.00, 0.00, 0.00, 0.0, 4u },
    // 6: TalusScree
    { float3(0.240, 0.220, 0.200), float3(0.240, 0.220, 0.200), 0.88, 0.88, 0.00, 0.00, 0.65, 0.0, 5u },
    // 7: SoilClayLoam
    { float3(0.095, 0.074, 0.052), float3(0.070, 0.056, 0.032), 0.89, 0.90, 0.00, 0.16, 0.00, 0.0, 6u },
    // 8: SandAeolian
    { float3(0.540, 0.440, 0.300), float3(0.540, 0.440, 0.300), 0.88, 0.88, 0.00, 0.00, 0.65, 0.0, 7u },
    // 9: OrganicTurfMoss
    { float3(0.068, 0.128, 0.044), float3(0.048, 0.104, 0.030), 0.92, 0.90, 0.00, 0.42, 0.00, 0.0, 8u },
    // 10: SnowFirn
    { float3(0.820, 0.850, 0.900), float3(0.840, 0.880, 0.940), 0.52, 0.52, 0.00, 0.00, 0.00, 1.0, 9u },
    // 11: GlacialBlueIce
    { float3(0.620, 0.740, 0.840), float3(0.260, 0.520, 0.700), 0.42, 0.26, 0.00, 0.00, 0.00, 1.0, 10u },
    // 12: MoltenSilicateCrust
    { float3(0.068, 0.064, 0.060), float3(0.760, 0.820, 0.880), 0.42, 0.24, 0.00, 0.00, 0.00, 0.0, 2u },
    // 13: MetamorphicGneiss
    { float3(0.195, 0.200, 0.215), float3(0.095, 0.098, 0.108), 0.72, 0.78, 0.00, 0.00, 0.00, 0.0, 0u },
    // 14: MetamorphicMarble
    { float3(0.710, 0.700, 0.670), float3(0.520, 0.525, 0.515), 0.44, 0.54, 0.00, 0.00, 0.00, 0.0, 3u },
    // 15: MetamorphicQuartzite
    { float3(0.560, 0.540, 0.505), float3(0.455, 0.435, 0.410), 0.56, 0.64, 0.00, 0.00, 0.00, 0.0, 0u },
    // 16: DarkSlate
    { float3(0.115, 0.125, 0.142), float3(0.072, 0.078, 0.090), 0.64, 0.72, 0.00, 0.00, 0.00, 0.0, 1u },
    // 17: PeatHumus
    { float3(0.048, 0.036, 0.025), float3(0.034, 0.026, 0.018), 0.88, 0.84, 0.00, 0.35, 0.00, 0.0, 8u },
    // 18: CarbonaceousCoalSeam
    { float3(0.028, 0.027, 0.030), float3(0.045, 0.044, 0.048), 0.46, 0.56, 0.04, 0.00, 0.00, 0.0, 2u },
    // 19: FerruginousLaterite
    { float3(0.365, 0.155, 0.072), float3(0.255, 0.105, 0.052), 0.86, 0.88, 0.00, 0.00, 0.18, 0.0, 6u },
    // 20: IronOxideHematite
    { float3(0.245, 0.155, 0.145), float3(0.165, 0.105, 0.100), 0.42, 0.52, 0.45, 0.00, 0.00, 0.0, 2u },
    // 21: CrystallineQuartzVein
    { float3(0.780, 0.775, 0.760), float3(0.640, 0.650, 0.665), 0.34, 0.44, 0.00, 0.00, 0.00, 0.0, 0u },
    // 22: CopperSulfideOre
    { float3(0.520, 0.380, 0.195), float3(0.210, 0.340, 0.250), 0.36, 0.50, 0.58, 0.00, 0.00, 0.0, 2u },
    // 23: NativeMetalQuartzVein
    { float3(0.850, 0.670, 0.280), float3(0.740, 0.720, 0.680), 0.28, 0.38, 0.85, 0.00, 0.00, 0.0, 0u },
    // 24: RiverCobbleGravel
    { float3(0.285, 0.268, 0.238), float3(0.175, 0.160, 0.140), 0.76, 0.82, 0.00, 0.00, 0.72, 0.0, 5u },
    // 25: ChalkTravertine
    { float3(0.735, 0.715, 0.650), float3(0.640, 0.610, 0.535), 0.82, 0.85, 0.00, 0.00, 0.00, 0.0, 3u },
    // 26: VolcanicTuffScoria
    { float3(0.115, 0.088, 0.078), float3(0.215, 0.200, 0.190), 0.86, 0.88, 0.02, 0.00, 0.25, 0.0, 2u },
    // 27: DesiccatedClayCrust
    { float3(0.435, 0.355, 0.265), float3(0.340, 0.270, 0.205), 0.88, 0.90, 0.00, 0.00, 0.10, 0.0, 6u },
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
