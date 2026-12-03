#pragma once

#include "sphere/fn/SphereColumnLoad.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <memory>
#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::sim {
struct SphereSubductionScratch;

struct SphereSubductionScratchDeleter {
    void operator()(SphereSubductionScratch* s) const noexcept;
};
using SphereSubductionScratchPtr = std::unique_ptr<SphereSubductionScratch, SphereSubductionScratchDeleter>;

SphereSubductionScratchPtr makeSphereSubductionScratch();

struct MegathrustPeak {
    double moment{};
    double massKg{};
    int32_t cell{-1};
};

void remeltOpenCrust(planet::Planet& planet);
void moveSphereCrust(planet::Planet& planet, std::span<const double> flux, double dtYears, core::Workers* workers,
                     bool writeDivergence = true);
std::vector<tectonics::ArcSupply> subductSphereCrust(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr,
                                        std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                                        std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                                        std::vector<double>* edgeSlipAccumM = nullptr);
void subductSphereCrustInto(planet::Planet& planet, double dtYears, std::vector<tectonics::ArcSupply>& arcSupply,
                            core::Workers* workers = nullptr,
                            std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                            std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                            std::vector<double>* edgeSlipAccumM = nullptr,
                            SphereSubductionScratch* scratch = nullptr,
                            std::span<const SphereColumnLoad> cachedColumnLoads = {},
                            bool finalizePaths = true,
                            std::span<const double> precomputedEdgeClosing = {},
                            bool isFirstSubstep = true,
                            bool accumulateArc = false);
void recordStepMegathrustQuake(planet::Planet& planet, std::span<const double> edgeSlipM, core::Workers* workers = nullptr);
void exchangeSphereCrust(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr);
void updateSphereCrustGeotherm(planet::Planet& planet, core::Workers* workers = nullptr);

} // namespace derivean::sim
