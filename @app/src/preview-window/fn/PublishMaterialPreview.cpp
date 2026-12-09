#include "preview-window/fn/PublishMaterialPreview.hpp"

#include "closed-settling-inspector/fn/PublishClosedSettling.hpp"
#include "cooling-settling-inspector/fn/PublishCoolingSettlingSphere.hpp"
#include "segregation-inspector/fn/PublishSegregationComparison.hpp"
#include "settling-enthalpy-inspector/fn/PublishCoupledSettling.hpp"
#include "settling-interface-inspector/fn/PublishSettlingInterfaceCooling.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::ui {

bool publishMaterialPreview(DiagnosticHud& inspector, Preview preview, double elapsedSeconds) {
    switch (preview) {
        case Preview::Segregation:
            return publishSegregationComparison(inspector, elapsedSeconds);
        case Preview::CoupledSettling:
            return publishCoupledSettling(inspector, elapsedSeconds);
        case Preview::ClosedSphere:
            return publishClosedSettling(inspector, elapsedSeconds);
        case Preview::SettlingInterface:
            return publishSettlingInterfaceCooling(inspector, elapsedSeconds);
        case Preview::CoolingSettlingSphere:
            return publishCoolingSettlingSphere(inspector, elapsedSeconds);
        case Preview::CoolingSettlingConvection:
            return publishCoolingSettlingSphere(inspector, elapsedSeconds, true);
        case Preview::PostImpactState:
            return inspector.publishPostImpactState();
        case Preview::ElasticSample:
            return inspector.initializeElasticSamplePreview();
        case Preview::ElasticShear:
            return inspector.initializeElasticSamplePreview(ElasticSampleMode::Shear);
        case Preview::FlowDrivenShear:
            return inspector.initializeElasticSamplePreview(ElasticSampleMode::FlowDrivenShear);
        case Preview::PressureDrivenShear:
            return inspector.initializeElasticSamplePreview(ElasticSampleMode::PressureDrivenShear);
        case Preview::ViscousMomentum:
            return inspector.initializeViscousMomentumPreview();
        case Preview::ConnectedLiquidColumns:
            return inspector.initializeConnectedColumnPreview();
        case Preview::PlasticShear:
            return inspector.initializePlasticShearPreview();
        case Preview::InclinedShear:
            return inspector.initializeInclinedShearPreview();
        case Preview::GranularSlope:
            return inspector.initializeGranularSlopePreview();
        case Preview::GranularPile:
            return inspector.initializeGranularPilePreview();
        case Preview::GranularSurface:
            return inspector.initializeGranularSurfacePreview();
        case Preview::ThermalColumnPair:
            return inspector.initializeThermalColumnPairPreview();
        case Preview::ThermalBuoyancy:
            return inspector.initializeThermalBuoyancyPreview();
        case Preview::ThermalCirculation:
            return inspector.initializeThermalCirculationPreview();
        default:
            return false;
    }
}

} // namespace derivean::application::ui
