#pragma once

namespace derivean::simulation::iron {
struct Compression {
    double pressurePascals;
    double bulkModulusPascals;
    double coldEnergyJoulesPerMole;
    double oscillatorRatio;
    double referenceOscillatorRatio;
    double electronicCoefficient;
    double electronicEnergyChangeJoulesPerMole;
};
} // namespace derivean::simulation::iron
