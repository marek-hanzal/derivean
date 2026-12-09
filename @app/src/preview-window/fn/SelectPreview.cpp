#include "preview-window/fn/SelectPreview.hpp"

namespace derivean::application {

namespace {

constexpr PreviewWindow previewWindows[] = {
    {Preview::Surface, "--surface", "DeRivean · Planet surface", "ui/planet-surface.rml"},
    {Preview::FreeSurface, "--free-surface-lab", "DeRivean · Crack under cooling load", "ui/free-surface-lab.rml"},
    {Preview::Globe, "--thermal-globe", "DeRivean", "ui/thermal-globe.rml"},
    {Preview::Segregation, "--segregation", "DeRivean · Metal segregation", "ui/segregation.rml"},
    {Preview::Mixture, "--mixture", "DeRivean · Mixture cooling", "ui/mixture-cooling.rml", false},
    {Preview::CoupledSettling, "--coupled-settling", "DeRivean · Settling and heat", "ui/coupled-settling.rml"},
    {Preview::ClosedSphere, "--coupled-sphere", "DeRivean · Closed sphere", "ui/closed-settling-sphere.rml"},
    {Preview::SettledCooling, "--settled-cooling", "DeRivean · Settled mixture cooling", "ui/settled-cooling.rml"},
    {Preview::SettlingInterface, "--settling-interface", "DeRivean · Settling and solidification", "ui/settling-interface.rml"},
    {Preview::CoolingSettlingSphere, "--cooling-settling-sphere", "DeRivean · Whole sphere cooling and settling", "ui/cooling-settling-sphere.rml"},
    {Preview::CoolingSettlingConvection, "--compare-sphere-convection", "DeRivean · Whole sphere convection comparison", "ui/cooling-settling-convection.rml"},
    {Preview::PostImpactState, "--year-zero", "DeRivean · Year 0 after Theia", "ui/post-impact-state.rml", false},
    {Preview::PostImpactCooling, "--post-impact-cooling", "DeRivean · Cooling after Theia", "ui/post-impact-cooling.rml"},
    {Preview::ElasticSample, "--elastic-sample", "DeRivean · Elastic compression", "ui/elastic-sample.rml", false},
    {Preview::ElasticShear, "--elastic-shear", "DeRivean · Elastic shear", "ui/elastic-sample.rml", false},
    {Preview::FlowDrivenShear, "--flow-driven-shear", "DeRivean · Flow-driven shear", "ui/elastic-sample.rml", false},
    {Preview::PressureDrivenShear, "--pressure-driven-shear", "DeRivean · Pressure-driven shear", "ui/elastic-sample.rml", false},
    {Preview::ViscousMomentum, "--viscous-momentum", "DeRivean · Viscous momentum exchange", "ui/viscous-momentum.rml", false},
    {Preview::ConnectedLiquidColumns, "--connected-columns", "DeRivean · Connected liquid columns", "ui/connected-columns.rml", false},
    {Preview::PlasticShear, "--plastic-shear", "DeRivean · Permanent shear deformation", "ui/plastic-shear.rml", false},
    {Preview::InclinedShear, "--inclined-shear", "DeRivean · Gravity-driven slope deformation", "ui/inclined-shear.rml", false},
    {Preview::GranularSlope, "--granular-slope", "DeRivean · Dry granular slope", "ui/granular-slope.rml", false},
    {Preview::GranularPile, "--granular-pile", "DeRivean · Dry granular pile", "ui/granular-pile.rml", false},
    {Preview::GranularSurface, "--granular-surface-lab", "DeRivean · Dry granular surface", "ui/granular-surface-lab.rml", false},
    {Preview::ThermalColumnPair, "--thermal-column-pair", "DeRivean · Heat across mantle columns", "ui/thermal-column-pair.rml", false},
    {Preview::ThermalBuoyancy, "--thermal-buoyancy", "DeRivean · Thermal buoyancy", "ui/thermal-buoyancy.rml", false},
    {Preview::ThermalCirculation, "--thermal-circulation", "DeRivean · Thermal circulation", "ui/thermal-circulation.rml", false},
};

} // namespace

const PreviewWindow& selectPreview(std::string_view argument) noexcept {
    for (const auto& preview : previewWindows) {
        if (preview.argument == argument) {
            return preview;
        }
    }
    return previewWindows[0];
}

} // namespace derivean::application
