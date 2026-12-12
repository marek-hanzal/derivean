#pragma once

#include "convection/schema/ExchangeFace.hpp"
#include "mantle-solve/fn/LayeredSystem.hpp"

namespace derivean::simulation::mantle {

// Cell storage is column-major. A side has one flux, shared by both volumes.
struct FlowState {
    Levels levels;
    std::vector<convection::ExchangeFace> interfaces;
    Field mass;
    Field specificEnthalpy;
    Field damping;
    Field pressure;
    Field outward;
    Field lateral;
    Field exchange;
    std::vector<std::size_t> tracers;
    planet::StepProgress* progress = nullptr;
};

} // namespace derivean::simulation::mantle
