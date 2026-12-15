#pragma once
#include "gravity/schema/BarnesHutTree.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::gravity {
struct GravityField;
using GravityView = std::shared_ptr<const GravityField>;

// Retain the exact source object. Distinct candidates can have the same revision number.
struct GravityField {
    const std::shared_ptr<const world::MaterialFields> fields;
    const std::vector<double> massesKilograms;
    const std::vector<world::Vector3Double> centroidsMeters;
    const std::vector<double> equivalentRadiiMeters;
    const BarnesHutTree tree;

  private:
    // Only the assembler can bind derived masses, equivalent spheres and tree to a particular inventory.
    friend std::expected<GravityView, std::string> assembleGravityField(std::shared_ptr<const world::MaterialFields>);

    GravityField(std::shared_ptr<const world::MaterialFields> source, std::vector<double> masses,
                 std::vector<world::Vector3Double> centroids, std::vector<double> equivalentRadii,
                 BarnesHutTree accelerationTree)
        : fields(std::move(source)), massesKilograms(std::move(masses)), centroidsMeters(std::move(centroids)),
          equivalentRadiiMeters(std::move(equivalentRadii)), tree(std::move(accelerationTree)) {
    }
};
} // namespace derivean::simulation::gravity
