#include "petrology/fn/FelsicChannelProfile.hpp"

#include "core/fn/Exact.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/FelsicCreep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>

namespace derivean::petrology {
namespace {

constexpr double Exponent = FelsicStressExponent;
constexpr double ActivationK = FelsicActivationJMol / 8.31446261815324;
constexpr double UniformSweep = (Exponent + 1.0) / (Exponent + 2.0);
constexpr std::array<double, 8> GaussX{
    0.0198550717512319, 0.101666761293187, 0.237233795041836, 0.408282678752175,
    0.591717321247825, 0.762766204958164, 0.898333238706813, 0.980144928248768};
constexpr std::array<double, 8> GaussW{
    0.0506142681451881, 0.111190517226687, 0.156853322938944, 0.181341891689181,
    0.181341891689181, 0.156853322938944, 0.111190517226687, 0.0506142681451881};

struct ShearNode {
    double depth;
    double fluidity;
};

struct Flow {
    double logScale{};
    double centre{0.5};
    double sweep{UniformSweep};
    double kelvin{};
};

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

double slopeFactor(double distance) {
    const double squared = distance * distance;
    return squared * distance * core::exact::pow(distance, Exponent - 4.0);
}

double stressZero(std::span<const ShearNode> nodes) {
    // At fixed pressure gradient, the stress is linear in depth. The net
    // signed shear rate must vanish for both stationary walls (Jones & Maclennan
    // 2005, Appendix A, credits/planet.md). Solve for the zero-stress plane.
    double support = 0.0, depthMoment = 0.0;
    for (const auto& node : nodes) {
        support += node.fluidity;
        depthMoment += node.fluidity * node.depth;
    }
    if (!(support > 0.0)) return 0.5;
    double low = 0.0, high = 1.0, centre = depthMoment / support;
    for (int step = 0; step < 80; ++step) {
        double shear = 0.0, gradient = 0.0;
        for (const auto& node : nodes) {
            const double offset = centre - node.depth;
            const double factor = node.fluidity * slopeFactor(std::abs(offset));
            shear += factor * offset;
            gradient += factor;
        }
        if (std::abs(shear) <= 8.0 * std::numeric_limits<double>::epsilon() * gradient) return centre;
        if (shear > 0.0) high = centre;
        else low = centre;
        const double middle = std::midpoint(low, high);
        if (middle == low || middle == high) return middle;
        // Near a thin hot wall the Newton step can remove only a fixed
        // fraction of the distance. Finish with a bounded bisection.
        const double next = centre - shear / (Exponent * gradient);
        centre = step < 16 && next > low && next < high ? next : middle;
    }
    return centre;
}

template<class Profile>
Flow solveFlow(double hotK, const Profile& temperature, double transition) {
    // Split the quadrature at the temperature plateau and at successive
    // levels of Arrhenius attenuation, so a thin hot layer stays resolved.
    std::array<double, 7> boundaries{0.0, transition, 1.0};
    std::size_t count = 3;
    const double t0 = temperature(0.0), tMid = temperature(transition), t1 = temperature(1.0);
    const auto splitRamp = [&](double z0, double z1, double k0, double k1) {
        if (k0 == k1 || z1 <= z0) return;
        for (const double drop : {0.0, 4.0, 16.0, 40.0}) {
            const double kelvin = ActivationK / (ActivationK / hotK + drop);
            if (kelvin > std::min(k0, k1) && kelvin < std::max(k0, k1) && count < boundaries.size())
                boundaries[count++] = z0 + (z1 - z0) * (kelvin - k0) / (k1 - k0);
        }
    };
    splitRamp(0.0, transition, t0, tMid);
    splitRamp(transition, 1.0, tMid, t1);
    auto activeBounds = std::span(boundaries).first(count);
    std::ranges::sort(activeBounds);

    std::array<ShearNode, 48> storage;
    std::size_t written = 0;
    for (std::size_t band = 1; band < count; ++band) {
        const double from = activeBounds[band - 1], span = activeBounds[band] - from;
        if (span <= 0.0) continue;
        for (std::size_t i = 0; i < GaussX.size(); ++i) {
            const double depth = from + span * GaussX[i];
            const double kelvin = std::min(temperature(depth), hotK);
            const double relative = kelvin > 0.0 ? core::exact::exp((ActivationK / hotK) * ((kelvin - hotK) / kelvin)) : 0.0;
            storage[written++] = {depth, GaussW[i] * span * relative};
        }
    }
    const auto nodes = std::span(storage).first(written);
    const double centre = stressZero(nodes);
    double flux = 0.0, depthMoment = 0.0, heatMoment = 0.0;
    const auto integrate = [&](double low, double high, double velocity) {
        if (high <= low || velocity <= 0.0) return;
        const double midpoint = std::midpoint(low, high);
        const double volume = (high - low) * velocity;
        flux += volume;
        depthMoment += volume * midpoint;
        heatMoment += volume * temperature(midpoint);
    };
    // Integrate inwards from either no-slip wall. Both halves build positive
    // velocity, avoiding subtraction of nearly equal shear at the cold wall.
    double leftDepth = 0.0, leftVelocity = 0.0;
    for (const auto& node : nodes) {
        if (node.depth > centre) break;
        integrate(leftDepth, node.depth, leftVelocity);
        const double offset = centre - node.depth;
        leftVelocity += node.fluidity * slopeFactor(offset) * offset;
        leftDepth = node.depth;
    }
    double rightDepth = 1.0, rightVelocity = 0.0;
    for (auto node = nodes.rbegin(); node != nodes.rend(); ++node) {
        if (node->depth <= centre) break;
        integrate(node->depth, rightDepth, rightVelocity);
        const double offset = node->depth - centre;
        rightVelocity += node->fluidity * slopeFactor(offset) * offset;
        rightDepth = node->depth;
    }
    integrate(leftDepth, centre, leftVelocity);
    integrate(centre, rightDepth, rightVelocity);
    if (!(flux > 0.0)) return {-std::numeric_limits<double>::infinity(), 0.5, 0.0, 0.0};
    const double logScale = core::exact::log(flux) + (Exponent + 1.0) * std::numbers::ln2 + core::exact::log(Exponent + 2.0);
    return {std::min(logScale, 0.0), depthMoment / flux,
            std::min(1.0, flux / std::max(leftVelocity, rightVelocity)), heatMoment / flux};
}

Flow interpolate(const Flow& a, const Flow& b, double x) {
    return {flerp(a.logScale, b.logScale, x), flerp(a.centre, b.centre, x), flerp(a.sweep, b.sweep, x)};
}

Flow linearFlow(double coldK, double hotK) {
    constexpr int TemperatureSteps = 32, ContrastSteps = 128;
    constexpr double LowActivation = ActivationK / PrimordialSolidusK, HighActivation = ActivationK / 200.0;
    const double activation = ActivationK / hotK;
    if (activation > HighActivation)
        return solveFlow(hotK, [&](double depth) { return flerp(coldK, hotK, depth); }, 1.0);
    // Unit-thickness shape depends only on warm-end activation and fractional
    // contrast. The shape and log mobility stay smooth across many decades.
    using Table = std::array<std::array<Flow, ContrastSteps + 1>, TemperatureSteps + 1>;
    static const Table table = [] {
        Table values{};
        for (int i = 0; i <= TemperatureSteps; ++i) {
            const double warm = ActivationK / flerp(LowActivation, HighActivation, double(i) / TemperatureSteps);
            for (int j = 1; j <= ContrastSteps; ++j) {
                const double cold = warm * (1.0 - double(j) / ContrastSteps);
                values[i][j] = solveFlow(warm, [&](double depth) { return flerp(cold, warm, depth); }, 1.0);
            }
        }
        return values;
    }();
    const double temperatureIndex = std::clamp((activation - LowActivation) / (HighActivation - LowActivation), 0.0, 1.0) *
                                    TemperatureSteps;
    const double contrastIndex = std::clamp((hotK - coldK) / hotK, 0.0, 1.0) * ContrastSteps;
    const int i = std::min(int(temperatureIndex), TemperatureSteps - 1);
    const int j = std::min(int(contrastIndex), ContrastSteps - 1);
    const double u = temperatureIndex - i, v = contrastIndex - j;
    auto result = interpolate(interpolate(table[i][j], table[i][j + 1], v),
                              interpolate(table[i + 1][j], table[i + 1][j + 1], v), u);
    result.kelvin = flerp(coldK, hotK, result.centre);
    return result;
}

} // namespace

FelsicChannelProfile felsicChannelProfile(double topKelvin, double bottomKelvin) {
    if (!std::isfinite(topKelvin) || !std::isfinite(bottomKelvin)) return {};
    const double topK = std::max(0.0, topKelvin);
    const double bottomK = std::max(0.0, bottomKelvin);
    const double hotK = std::min(PrimordialSolidusK, std::max(topK, bottomK));
    if (!(hotK > 0.0)) return {};
    if (topK == bottomK || std::min(topK, bottomK) >= PrimordialSolidusK)
        return {hotK, std::min(topK, PrimordialSolidusK), 0.5, UniformSweep};
    Flow flow;
    if (std::max(topK, bottomK) <= PrimordialSolidusK) {
        flow = linearFlow(std::min(topK, bottomK), hotK);
        if (topK > bottomK) flow.centre = 1.0 - flow.centre;
    } else {
        const auto kelvinAt = [&](double depth) {
            return std::min(PrimordialSolidusK, flerp(topK, bottomK, depth));
        };
        const double transition = std::clamp((PrimordialSolidusK - topK) / (bottomK - topK), 0.0, 1.0);
        flow = solveFlow(hotK, kelvinAt, transition);
    }
    return {ActivationK / (ActivationK / hotK - flow.logScale), flow.kelvin, flow.centre, flow.sweep};
}

FelsicChannelProfile felsicChannelProfile(double topKelvin, double bottomKelvin, double midKelvin) {
    if (!std::isfinite(midKelvin)) return felsicChannelProfile(topKelvin, bottomKelvin);
    const double linearMid = 0.5 * (topKelvin + bottomKelvin);
    if (std::abs(midKelvin - linearMid) < 0.5) return felsicChannelProfile(topKelvin, bottomKelvin);
    if (!std::isfinite(topKelvin) || !std::isfinite(bottomKelvin)) return {};
    const double topK = std::max(0.0, topKelvin);
    const double botK = std::max(0.0, bottomKelvin);
    const double bulge = std::max(0.0, midKelvin) - 0.5 * (topK + botK);
    const auto kelvinAt = [&](double u) {
        return std::min(PrimordialSolidusK, std::max(0.0, flerp(topK, botK, u) + 4.0 * u * (1.0 - u) * bulge));
    };
    // Peak of quadratic T(u) = topK + (botK - topK + 4*bulge)*u - 4*bulge*u^2 on [0, 1].
    const double uPeak = bulge > 1.0e-9 ? std::clamp(0.5 + (botK - topK) / (8.0 * bulge), 0.0, 1.0) : 1.0;
    const double hotK = std::min(PrimordialSolidusK, std::max({topK, botK, kelvinAt(uPeak)}));
    if (!(hotK > 0.0)) return {};
    if (std::min(topK, botK) >= PrimordialSolidusK) return {hotK, PrimordialSolidusK, 0.5, UniformSweep};
    const Flow flow = solveFlow(hotK, kelvinAt, uPeak > 0.0 && uPeak < 1.0 ? uPeak : 0.5);
    if (!std::isfinite(flow.logScale)) return {};
    return {ActivationK / (ActivationK / hotK - flow.logScale), flow.kelvin, flow.centre, flow.sweep};
}

} // namespace derivean::petrology
