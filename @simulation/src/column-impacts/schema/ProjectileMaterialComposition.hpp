#pragma once

namespace derivean::simulation::columnImpacts {

// Data-driven projectile constituent mass fractions and heat capacity resolved strictly from BolideSpeciesCatalog EOS.
struct ProjectileMaterialComposition {
    double ironMassFraction = 0.0;
    double silicateMassFraction = 1.0;
    double specificHeatCapacityJoulesPerKilogramKelvin = 1250.0;
};

} // namespace derivean::simulation::columnImpacts
