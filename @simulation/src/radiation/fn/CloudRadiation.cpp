#include "radiation/fn/CloudRadiation.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::radiation {
namespace {

constexpr double StefanBoltzmann = 5.670374419e-8;
constexpr double IceDensityKgM3 = 917.0;

// 37-band Dayspring/48 solar weights (Nicholls & Soucasse 2025; Prša et al. 2016)
// and Pluriel et al. (2019) Table 4 cloud absorption & transport-scattering
// efficiencies per optical depth. See credits/atmosphere.md.
constexpr std::array<double, CloudSolarBands> SolarShare{
    3.421376191e-01, 1.694491275e-01, 8.036883098e-02, 7.345345427e-02,
    6.486641860e-02, 5.560850717e-02, 4.646480534e-02, 3.797649009e-02,
    3.045322716e-02, 2.402272641e-02, 1.868351174e-02, 1.435410144e-02,
    1.091221954e-02, 8.219720809e-03, 6.142640935e-03, 4.558714452e-03,
    3.362899669e-03, 2.467809207e-03, 1.802642596e-03, 1.311534182e-03,
    9.508164872e-04, 6.872179814e-04, 4.953120910e-04, 3.561774506e-04,
    2.555561048e-04, 1.830511660e-04, 1.308820718e-04, 9.345475295e-05,
    6.664268354e-05, 4.746934993e-05, 3.377825951e-05, 2.401350686e-05,
    1.705626674e-05, 1.210930479e-05, 8.591946433e-06, 1.317191156e-05,
    7.697382495e-06,
};

constexpr double SolarCloud[CloudSolarBands][2]{
    {0.000000000e+00, 1.500000000e-01}, {0.000000000e+00, 1.500000000e-01},
    {0.000000000e+00, 1.500000000e-01}, {0.000000000e+00, 1.500000000e-01},
    {0.000000000e+00, 1.500000000e-01}, {0.000000000e+00, 1.500000000e-01},
    {0.000000000e+00, 1.500000000e-01}, {0.000000000e+00, 1.500000000e-01},
    {0.000000000e+00, 1.500000000e-01}, {0.000000000e+00, 1.500000000e-01},
    {0.000000000e+00, 1.500000000e-01}, {3.348465469e-02, 1.449773018e-01},
    {6.872794957e-02, 1.396908076e-01}, {1.026863153e-01, 1.345970527e-01},
    {1.354064775e-01, 1.296890284e-01}, {1.669336130e-01, 1.249599580e-01},
    {1.973108860e-01, 1.204033671e-01}, {2.265803983e-01, 1.160129403e-01},
    {2.547825448e-01, 1.117826183e-01}, {2.819565811e-01, 1.077065128e-01},
    {3.081398128e-01, 1.037790281e-01}, {3.333683691e-01, 9.999474464e-02},
    {3.576767475e-01, 9.634848787e-02}, {3.810986834e-01, 9.283519748e-02},
    {4.036661427e-01, 8.945007859e-02}, {4.254107557e-01, 1.005477099e-01},
    {4.463627403e-01, 1.083981164e-01}, {4.665504513e-01, 1.152624228e-01},
    {4.860024422e-01, 1.212193282e-01}, {5.047453824e-01, 1.263417723e-01},
    {5.228052485e-01, 1.306976942e-01}, {5.095699313e-01, 1.267307872e-01},
    {5.015483799e-01, 1.236894051e-01}, {4.926806346e-01, 1.201560587e-01},
    {4.831007670e-01, 1.162457143e-01}, {4.647045163e-01, 1.086768066e-01},
    {4.101236557e-01, 8.749394265e-02},
};

CloudScatteringLayer cloudLayer(double tau, double absorption, double scattering) {
    // Heng et al. (2014) Eqs. 24-25 hemispheric two-stream solution with D = 2.
    // Inputs are per-optical-depth co-albedo (1 - omega_0) and transport scattering omega_0*(1 - g).
    if (absorption == 0.0) {
        const double scattered = tau * scattering;
        const double t = 1.0 / (1.0 + scattered);
        return {scattered < 1.0 ? scattered * t : 1.0 - t, t, 0.0};
    }
    const double root = std::sqrt(absorption);
    const double total = std::sqrt(absorption + scattering);
    const double ratio = root / total;
    const double reflection = scattering / (total * total * (1.0 + ratio) * (1.0 + ratio));
    const double loss = 2.0 * ratio / (1.0 + ratio);
    const double exponent = -2.0 * root * total * tau;
    const double decayLoss = -core::exact::expm1(exponent);
    const double decay = core::exact::exp(exponent);
    const double returning = 1.0 + reflection * decay;
    const double denominator = (decayLoss + decay * loss) * returning;
    return {reflection * decayLoss * (1.0 + decay) / denominator,
            decay * loss * (1.0 + reflection) / denominator, loss * decayLoss / returning};
}

double returnGap(double reflectance, double upperLoss) {
    return (1.0 - reflectance) + upperLoss * reflectance;
}

double addCloudReflection(const CloudScatteringLayer& cloud, double lower) {
    const double denominator = returnGap(lower, 1.0 - cloud.reflection);
    if (denominator <= 0.0) return 0.0;
    const double nonreflecting = 1.0 - lower;
    // Difference of adding the cloud and using the lower column alone.
    // Keeps a transparent insertion and a perfect reflector exact.
    return (cloud.reflection * nonreflecting * nonreflecting -
            lower * cloud.absorption * (2.0 * cloud.transmission + cloud.absorption)) / denominator;
}

// Geometric-optics cloud extinction optical depth tau = Q_ext * (3/4) * W / (rho * r_e)
// with Q_ext = 2 -> tau = 1.5 * W / (rho * r_e) (Stephens 1978 Eq. 5; Ackerman & Marley 2001 Eq. 16).
double cloudOpticalDepth(double liquidKgM2, double iceKgM2, double liquidRadiusM, double iceRadiusM) {
    double tau = 0.0;
    if (liquidKgM2 > 0.0 && liquidRadiusM > 0.0)
        tau += (1.5 / physics::LiquidEquivalentDensity) * (liquidKgM2 / liquidRadiusM);
    if (iceKgM2 > 0.0 && iceRadiusM > 0.0)
        tau += (1.5 / IceDensityKgM3) * (iceKgM2 / iceRadiusM);
    return tau;
}

} // namespace

PreparedCloudOptics prepareCloudOptics(ShortwaveGasColumn aboveGas, double cloudTopKelvin,
                                       double liquidKgM2, double iceKgM2,
                                       double liquidRadiusM, double iceRadiusM) {
    const double liquid = std::max(0.0, liquidKgM2);
    const double ice = std::max(0.0, iceKgM2);
    if ((liquid == 0.0 && ice == 0.0) || !(cloudTopKelvin > 0.0) || !std::isfinite(cloudTopKelvin))
        return {};
    const double tau = cloudOpticalDepth(liquid, ice, liquidRadiusM, iceRadiusM);
    if (!(tau > 0.0) || !std::isfinite(tau)) return {};

    PreparedCloudOptics prepared;
    prepared.active = true;
    prepared.topKelvin = cloudTopKelvin;
    prepared.aboveShortwave = shortwaveAtmosphere(aboveGas, cloudTopKelvin);
    for (std::size_t b = 0; b < CloudSolarBands; ++b)
        prepared.solarLayers[b] = cloudLayer(tau, SolarCloud[b][0], SolarCloud[b][1]);
    // Stephens (1978) Eq. 14 broadband thermal-IR emissivity: k_IR ~ 142.5 m^2/kg at r_e = 10 um
    // (tau = 150 * LWP -> 0.95 * tau = 142.5 * LWP, midpoint of Stephens 130-158 m^2/kg).
    prepared.irEmissivity = std::clamp(-core::exact::expm1(-0.95 * tau), 0.0, 1.0);
    return prepared;
}

double cloudReflectedDeltaAt(const PreparedCloudOptics& prepared, const ShortwaveOptics& clearShortwave,
                             std::size_t surfaceIndex) {
    if (!prepared.active || surfaceIndex >= ShortwaveGroundAlbedo.size()) return 0.0;
    const auto& above = prepared.aboveShortwave;
    const double loss = above.bottomLoss;
    const double path = above.whiteSurfaceReturn * loss;
    if (path <= 0.0) return 0.0;
    const double clearR = clearShortwave.reflected(ShortwaveGroundAlbedo[surfaceIndex]);
    // Invert the passive adding formula for the lower reflector, clamping
    // into the upper layer's black/white limits.
    const double returned = std::clamp(clearR - above.blackReflectance, 0.0, above.whiteSurfaceReturn);
    const double lower = std::min(1.0, returned / (path + (1.0 - loss) * returned));
    const double incoming = path / returnGap(lower, loss);
    double change = 0.0;
    for (std::size_t b = 0; b < CloudSolarBands; ++b) {
        const double delta = addCloudReflection(prepared.solarLayers[b], lower);
        const double cloudy = std::clamp(lower + delta, 0.0, 1.0);
        change += SolarShare[b] * incoming * (delta / returnGap(cloudy, loss));
    }
    return std::clamp(change, -clearR, 1.0 - clearR);
}

ShortwaveCover cloudReflectedDelta(const PreparedCloudOptics& prepared, const ShortwaveOptics& clearShortwave) {
    ShortwaveCover result{};
    if (!prepared.active) return result;
    const auto& above = prepared.aboveShortwave;
    const double loss = above.bottomLoss;
    const double path = above.whiteSurfaceReturn * loss;
    if (path <= 0.0) return result;
    for (std::size_t g = 0; g < result.size(); ++g)
        result[g] = cloudReflectedDeltaAt(prepared, clearShortwave, g);
    return result;
}

double cloudAboveVaporPa(const ShortwaveGasColumn& above) {
    if (!(above.waterKgM2 > 0.0)) return 0.0;
    // Matches WaterPartition.cpp & AirGasMix.cpp molar masses (kg/mol).
    const double molesH2O = above.waterKgM2 / 0.018015;
    const double molesDry = above.carbonDioxideKgM2 / 0.04401
        + above.nitrogenKgM2 / 0.028014 + above.oxygenKgM2 / 0.031998;
    const double totalMoles = molesH2O + molesDry;
    if (!(totalMoles > 0.0)) return 0.0;
    const double totalMass = above.waterKgM2 + above.carbonDioxideKgM2 + above.nitrogenKgM2 + above.oxygenKgM2;
    return physics::Gravity * totalMass * (molesH2O / totalMoles);
}

double cloudLongwaveDeltaWm2(const PreparedCloudOptics& prepared, double clearLongwaveWm2,
                             double skinKelvin, double aboveVaporPa) {
    if (!prepared.active || !(prepared.irEmissivity > 0.0) ||
        !(clearLongwaveWm2 > 0.0) || !std::isfinite(clearLongwaveWm2))
        return 0.0;
    // Cloud top radiates no colder than the radiative skin temperature and never
    // cools below the clear-sky flux when the atmosphere above is already colder.
    // Overlying H₂O IR optical depth (Carone et al. 2025, Eq. 38-50: kappa_v =
    // sqrt(0.75 * 0.25 / (g * p0)) = 4.344e-4 Pa^-1) attenuates cloud LW forcing
    // as warm moist atmospheres become optically thick above cloud top.
    // Preserves d(OLR)/dT > 0 everywhere (Stephens 1978; Stephens et al. 2012).
    const double emitK = std::max(prepared.topKelvin, std::max(0.0, skinKelvin));
    const double e2 = emitK * emitK;
    const double cloudTopFlux = StefanBoltzmann * e2 * e2;
    double windowTransmission = 1.0;
    if (aboveVaporPa > 0.0) {
        // Carone et al. (2025) Eq. 38-50 Eddington IR window transmission 2 / (2 + tau_v):
        // closes smoothly as tropospheric H₂O continuum becomes optically thick above clouds.
        static const double waterOpticalDepthPerPa = std::sqrt(0.75 * 0.25 / (physics::Gravity * 1.013e5));
        windowTransmission = 2.0 / (2.0 + waterOpticalDepthPerPa * aboveVaporPa);
    }
    return -prepared.irEmissivity * windowTransmission * std::max(0.0, clearLongwaveWm2 - cloudTopFlux);
}

CloudRadiationDelta cloudRadiation(const CloudRadiationInputs& inputs) {
    if (!(inputs.clearLongwaveWm2 >= 0.0) || !std::isfinite(inputs.clearLongwaveWm2)) return {};
    ShortwaveGasColumn above{
        std::min(std::max(0.0, inputs.above.waterKgM2), std::max(0.0, inputs.total.waterKgM2)),
        std::min(std::max(0.0, inputs.above.carbonDioxideKgM2), std::max(0.0, inputs.total.carbonDioxideKgM2)),
        std::min(std::max(0.0, inputs.above.nitrogenKgM2), std::max(0.0, inputs.total.nitrogenKgM2)),
        std::min(std::max(0.0, inputs.above.oxygenKgM2), std::max(0.0, inputs.total.oxygenKgM2)),
    };
    const auto prepared = prepareCloudOptics(above, inputs.cloudKelvin, inputs.liquidKgM2, inputs.iceKgM2,
                                             inputs.liquidRadiusM, inputs.iceRadiusM);
    if (!prepared.active) return {};
    return {cloudReflectedDelta(prepared, inputs.clearShortwave),
            cloudLongwaveDeltaWm2(prepared, inputs.clearLongwaveWm2, inputs.skinKelvin, cloudAboveVaporPa(above))};
}

} // namespace derivean::radiation
