#include "GpuContractTests.hpp"
#include "IsostaticReliefContractTests.hpp"
#include "interior/conduction/ConductionChecks.hpp"
#include "interior/radiogenic/RadiogenicChecks.hpp"
#include "interior/convection/ConvectionChecks.hpp"
#include "interior/diffusion/DiffusionChecks.hpp"
#include "interior/spatial/SpatialChecks.hpp"
#include "interior/differentiation/DifferentiationChecks.hpp"

namespace derivean::application::test {

bool verifyInteriorThermalEngineAndCrustGrowth93(const render::device::GraphicsDevice& graphicsDevice) {
    return verifyIndependentRadiogenicHeating(graphicsDevice) &&
           verifyIsostaticReliefBounds(graphicsDevice) &&
           interior::conduction::verifyConductiveEnergyClosure(graphicsDevice) &&
           interior::conduction::verifyConductiveStepInvariance(graphicsDevice) &&
           interior::radiogenic::verifyInsulatedRadiogenicWarp(graphicsDevice) &&
           interior::convection::verifyMantlePlumeDevelopment(graphicsDevice) &&
           interior::diffusion::verifyLateralMantleDiffusion(graphicsDevice) &&
           interior::convection::verifyMantlePlumeCrustRemelt(graphicsDevice) &&
           interior::conduction::verifyCoolWaterDoesNotMeltCrust(graphicsDevice) &&
           interior::spatial::verifySurfaceInteriorBoundary(graphicsDevice) &&
           interior::convection::verifyDefaultMantleWarp(graphicsDevice) &&
           interior::convection::verifyBasalCrustErosion(graphicsDevice) &&
           interior::spatial::verifyNearbyInteriorAnchors(graphicsDevice) &&
           interior::convection::verifyMantleConvectionSwitch(graphicsDevice) &&
           interior::differentiation::verifyCrustDifferentiation(graphicsDevice) &&
           interior::differentiation::verifyCrustMassCap(graphicsDevice) &&
           interior::differentiation::verifyEquilibriumBatchMelting(graphicsDevice) &&
           interior::differentiation::verifyNearSolidusMeltSupply(graphicsDevice) &&
           interior::diffusion::verifyMantleDiffusivityInvariance(graphicsDevice) &&
           interior::conduction::verifyPiecewiseGeothermalExchange(graphicsDevice);
}

} // namespace derivean::application::test
