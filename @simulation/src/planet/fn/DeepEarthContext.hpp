#pragma once

#include "isostasy/fn/SurfaceElevation.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/MeltSupply.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/type/TectonicsContext.hpp"

namespace derivean::planet {

struct Planet;

tectonics::WaterLedgerView planetWaterLedger(Planet& planet);
tectonics::ColumnLoadView planetColumnLoadView(const Planet& planet);
tectonics::ElasticThicknessInput planetElasticThicknessInput(const Planet& planet);
tectonics::RockBudgetInput planetRockBudgetInput(const Planet& planet);
tectonics::LidStepView planetLidStepView(Planet& planet);
tectonics::CrustTransportContext planetCrustTransportContext(Planet& planet);
tectonics::CrustWaterStepContext planetCrustWaterContext(Planet& planet);
tectonics::RemeltCrustContext planetRemeltCrustContext(Planet& planet);
tectonics::CrustExchangeInput planetCrustExchangeInput(Planet& planet);
tectonics::CrustGeothermInput planetCrustGeothermInput(Planet& planet);
tectonics::SubductionContext planetSubductionContext(Planet& planet);
tectonics::MantleFeedbackInput planetMantleFeedbackInput(const Planet& planet);
tectonics::TectonicsContext planetTectonicsContext(Planet& planet);
isostasy::SurfaceElevationContext planetElevationContext(Planet& planet);
magmatism::MeltSupplyContext planetMeltSupplyContext(const Planet& planet);
magmatism::HeatPipesContext planetHeatPipesContext(Planet& planet);

void applySubductionCarbon(Planet& planet, const tectonics::SubductionCarbonStep& step);
void applyHeatPipeResult(Planet& planet, const magmatism::HeatPipeResult& result);

} // namespace derivean::planet
