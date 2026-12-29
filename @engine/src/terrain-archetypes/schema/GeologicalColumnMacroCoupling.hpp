#pragma once

namespace derivean::engine::terrainArchetypes {

// Column-hoisted local physical surface state bridging macro landform relief, active channel inundation, surficial
// debris/moraine cover, cryosphere ice strain, and differential-carving exposure identically across Band A and Band B.
struct GeologicalColumnMacroCoupling {
    double localMacroReliefMeters = 0.0;
    double localSurfaceFluidMask = 0.0;
    double localSurfaceFluidWetness = 0.0;
    double localSurfaceDebrisCoverFraction = 0.0;
    double localCryosphereIceMask = 1.0;
    double localCryosphereCrevasseStrain = 0.0;
    double localSoilMantleRetentionFactor = 1.0;
    double localDifferentialCarvingGate = 1.0;

    bool operator==(const GeologicalColumnMacroCoupling&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
