#pragma once

namespace derivean::petrology {

// Effective mafic crystal-to-melt H₂O concentration ratio.
// Aubaud et al. (2004), credits/planet.md.
inline constexpr double MaficCrystalWaterPartition = 0.01;

double batchMeltWaterFraction(double meltFraction);

struct MagmaticWaterPartition {
    double melt{};
    double rock{};
    double fluid{};
};

// Carrier masses are dry silicate in kg. Water is in m³ of liquid equivalent.
// Pressure is the H₂O fluid pressure in Pa. The crystal coefficient is a
// dimensionless concentration ratio in [0, 1]. Set silicic = true for rhyolitic/felsic
// melt solubility (Newman & Lowenstern 2002).
MagmaticWaterPartition partitionMagmaticWater(double waterM3, double moltenKg, double crystallineKg,
                                              double pressurePa, double crystalPartition,
                                              bool silicic = false);

} // namespace derivean::petrology
