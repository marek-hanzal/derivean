#pragma once

namespace derivean::simulation::planetColumns {

// Strictly conserved signed surface-reservoir mass exchanges [kg] accumulated across parallel stratigraphy mutations:
// positive values return liberated/expelled fluid or dissolved solutes to atmosphere/surface reservoirs, whereas
// negative values debit ambient dissolved solutes drawn into newly deposited subaqueous pore space.
struct SurfaceFluidAndSoluteExchange {
    double surfaceRunoffWaterMassKilograms = 0.0;
    double dissolvedCarbonateSoluteMassKilograms = 0.0;
    double dissolvedSilicaSoluteMassKilograms = 0.0;
    double dissolvedHaliteSaltMassKilograms = 0.0;

    void add(const SurfaceFluidAndSoluteExchange& other) noexcept {
        surfaceRunoffWaterMassKilograms += other.surfaceRunoffWaterMassKilograms;
        dissolvedCarbonateSoluteMassKilograms += other.dissolvedCarbonateSoluteMassKilograms;
        dissolvedSilicaSoluteMassKilograms += other.dissolvedSilicaSoluteMassKilograms;
        dissolvedHaliteSaltMassKilograms += other.dissolvedHaliteSaltMassKilograms;
    }
};

} // namespace derivean::simulation::planetColumns
