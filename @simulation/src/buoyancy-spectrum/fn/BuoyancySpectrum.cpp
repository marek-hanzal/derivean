#include "buoyancy-spectrum/fn/BuoyancySpectrum.hpp"

#include "buoyancy-spectrum/fn/BuoyancyOperator.hpp"
#include "buoyancy-spectrum/fn/ShearSeries.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "relief-potential/fn/ReliefPotential.hpp"

#include <cmath>
#include <utility>

namespace derivean::simulation::planet {

std::shared_ptr<const BuoyancySpectrum> prepareBuoyancySpectrum(const world::WorldGrid& grid,
                                                                std::span<const MantleEdge> edges) {
    auto transform = buildBuoyancyOperator(grid, edges);
    if (!transform) {
        return {};
    }
    auto coefficients = shearSeries(grid, transform->bound);
    if (coefficients.empty()) {
        return {};
    }
    auto spectrum = std::make_shared<BuoyancySpectrum>();
    spectrum->factors = prepareReliefFactors(*transform);
    if (!spectrum->factors) {
        return {};
    }
    spectrum->coefficients = std::move(coefficients);
    // At k = 0 the surface mode below the lid is linear in depth from its base.
    const auto& radii = grid.sphericalRadiiMeters;
    static_assert(mantleLayers == 4);
    const double thickness = radii[4] - radii[3];
    for (unsigned layer = 0; layer < spectrum->constantMeters.size(); ++layer) {
        const double depth = radii[3] - 0.5 * (radii[layer] + radii[layer + 1]);
        spectrum->constantMeters[layer] = -(radii[layer + 1] - radii[layer]) * depth / thickness;
    }
    return spectrum;
}

bool projectDeepShear(const world::WorldGrid& grid, const BuoyancySpectrum& spectrum,
                      std::span<const MantleResponse> responses, ShearWorkspace& workspace) {
    if (!spectrum.factors) {
        return false;
    }
    const auto& transform = spectrum.factors->transform;
    const auto& coefficients = spectrum.coefficients;
    const auto count = grid.totalCellCount;
    if (!count || transform.starts.size() != count + 1 || coefficients.empty() ||
        grid.cellAreasSquareMeters.size() != count || responses.size() != mantleLayers * count) {
        return false;
    }
    using Pair = std::array<double, 2>;
    const auto sample = [&](std::uint32_t cell) {
        return Pair{responses[cell].buoyancyMetersPerSecondSquared,
                    responses[count + cell].buoyancyMetersPerSecondSquared};
    };
    // Separate the constant before approximating the square-root dependence at zero.
    // Subtract a common origin so a uniform acceleration has exactly zero contrast.
    const auto origin = sample(0);
    Pair mean{};
    double area{};
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const auto value = sample(cell);
        const double weight = grid.cellAreasSquareMeters[cell];
        area += weight;
        for (unsigned layer = 0; layer < mean.size(); ++layer) {
            mean[layer] += weight * (value[layer] - origin[layer]);
        }
    }
    for (unsigned layer = 0; layer < mean.size(); ++layer) {
        mean[layer] = origin[layer] + mean[layer] / area;
        if (!std::isfinite(mean[layer])) {
            return false;
        }
    }
    auto& [previous, current, projected] = workspace;
    previous.resize(count);
    current.resize(count);
    projected.resize(count);
    bool varying{};
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const auto value = sample(cell);
        for (unsigned layer = 0; layer < mean.size(); ++layer) {
            const double contrast = value[layer] - mean[layer];
            current[cell][layer] = contrast;
            varying |= contrast != 0.;
            projected[cell][layer] =
                spectrum.constantMeters[layer] * mean[layer] + coefficients.front()[layer] * contrast;
        }
    }
    if (!varying) {
        return true;
    }

    // Hammond et al. (2011), section 6. X = I - 2L/bound reverses their axis.
    // The first entry of each row is the diagonal. Differences enforce X 1 = 1.
    for (std::size_t order = 1; order < coefficients.size(); ++order) {
        const auto& coefficient = coefficients[order];
        for (std::uint32_t cell = 0; cell < count; ++cell) {
            const auto center = current[cell];
            auto product = center;
            for (auto index = transform.starts[cell] + 1; index < transform.starts[cell + 1]; ++index) {
                const auto neighbor = current[transform.indices[index]];
                const double weight = transform.weights[index];
                for (unsigned layer = 0; layer < product.size(); ++layer) {
                    product[layer] += weight * (neighbor[layer] - center[layer]);
                }
            }
            for (unsigned layer = 0; layer < product.size(); ++layer) {
                const double next = order == 1 ? product[layer] : 2. * product[layer] - previous[cell][layer];
                previous[cell][layer] = next;
                projected[cell][layer] += coefficient[layer] * next;
            }
        }
        previous.swap(current);
    }
    return true;
}

} // namespace derivean::simulation::planet
