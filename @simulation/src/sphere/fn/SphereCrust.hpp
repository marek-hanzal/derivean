#pragma once

#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/type/SphereTectonics.hpp"

#include <memory>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;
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

void remeltOpenCrust(SpherePlanet& planet);
void moveSphereCrust(SpherePlanet& planet, std::span<const double> flux, double dtYears, core::Workers* workers,
                     bool writeDivergence = true);
std::vector<ArcSupply> subductSphereCrust(SpherePlanet& planet, double dtYears, core::Workers* workers = nullptr,
                                        std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                                        std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                                        std::vector<double>* edgeSlipAccumM = nullptr);
void subductSphereCrustInto(SpherePlanet& planet, double dtYears, std::vector<ArcSupply>& arcSupply,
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
void recordStepMegathrustQuake(SpherePlanet& planet, std::span<const double> edgeSlipM, core::Workers* workers = nullptr);
void exchangeSphereCrust(SpherePlanet& planet, double dtYears, core::Workers* workers = nullptr);
void updateSphereCrustGeotherm(SpherePlanet& planet, core::Workers* workers = nullptr);

} // namespace derivean::sim
