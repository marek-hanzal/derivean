#include "thermoelastic-strip/fn/EvaluateThermoelasticStrip.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runThermoelasticStripTests() {
    using namespace thermoelasticStrip;
    constexpr double youngModulus = 150e9;
    constexpr std::array<ThermalStrainSample, 2> uniform{{{0.0, -0.003}, {2.0, -0.003}}};
    constexpr std::array<ThermalStrainSample, 3> linear{{{3.0, -0.004}, {3.5, -0.003}, {5.0, 0.0}}};
    constexpr std::array<ThermalStrainSample, 3> triangular{{{0.0, -0.004}, {1.0, -0.002}, {2.0, -0.004}}};
    const auto empty = evaluateThermoelasticStrip({}, youngModulus);
    const auto uniformResponse = evaluateThermoelasticStrip(uniform, youngModulus);
    const auto linearResponse = evaluateThermoelasticStrip(linear, youngModulus);
    const auto triangularResponse = evaluateThermoelasticStrip(triangular, youngModulus);
    const bool noSolid = empty.heldMeanTensionPascals == 0.0 && empty.freeElasticEnergyJoulesPerSquareMeter == 0.0;
    const bool freeShortening = std::abs(uniformResponse.freeMeanStrain + 0.003) < 1e-14 &&
                                uniformResponse.freePeakTensionPascals < 1e-3 &&
                                uniformResponse.freeElasticEnergyJoulesPerSquareMeter < 1e-10;
    const bool heldEnergy = std::abs(uniformResponse.heldMeanTensionPascals - 450e6) < 1e-3 &&
                            std::abs(uniformResponse.heldElasticEnergyJoulesPerSquareMeter - 1.35e6) < 1e-6;
    const bool freeBending = std::abs(linearResponse.strainGradientPerMeter - 0.002) < 1e-14 &&
                             linearResponse.freePeakTensionPascals < 1e-3 &&
                             linearResponse.freeElasticEnergyJoulesPerSquareMeter < 1e-10;
    // The triangular profile leaves a piecewise linear elastic strain between
    // ±0.001 across the section. Its analytic mean square is 0.001² / 3.
    const bool nonlinearTension = std::abs(triangularResponse.freePeakTensionPascals - 150e6) < 1e-3 &&
                                  std::abs(triangularResponse.freeElasticEnergyJoulesPerSquareMeter - 50e3) < 1e-6 &&
                                  std::abs(triangularResponse.heldElasticEnergyJoulesPerSquareMeter - 1.4e6) < 1e-6;
    const bool passed = noSolid && freeShortening && heldEnergy && freeBending && nonlinearTension;
    std::printf("[thermoelastic-strip] %s | no solid %d, free shortening %d, held energy %d, free bending %d, "
                "nonlinear tension %d\n",
                passed ? "PASS" : "FAIL", noSolid, freeShortening, heldEnergy, freeBending, nonlinearTension);
    return passed ? 0 : 1;
}

} // namespace derivean::simulation::test
