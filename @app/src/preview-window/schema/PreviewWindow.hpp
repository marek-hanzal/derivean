#pragma once

#include <string_view>

namespace derivean::application {

enum class Preview {
    Globe, Segregation, Mixture, CoupledSettling, ClosedSphere, SettledCooling,
    SettlingInterface, CoolingSettlingSphere, ElasticSample, ElasticShear, FlowDrivenShear, PressureDrivenShear,
    ViscousMomentum, ConnectedLiquidColumns, PlasticShear, InclinedShear, GranularSlope, GranularPile, GranularSurface,
    ThermalColumnPair, ThermalBuoyancy, ThermalCirculation, CoolingSettlingConvection, PostImpactState, PostImpactCooling,
};

struct PreviewWindow {
    Preview kind;
    std::string_view argument;
    const char* title;
    const char* documentPath;
    bool hasTimeControls = true;
};

} // namespace derivean::application
