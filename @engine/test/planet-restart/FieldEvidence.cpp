#include "FieldEvidence.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldGradientRange.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <array>
#include <map>
#include <span>
#include <stdexcept>

namespace derivean::engine::test::planetRestart {
namespace {
std::string_view gradientUnit(world::MaterialFieldQuantity quantity) {
    switch (quantity) {
    case world::MaterialFieldQuantity::componentMass:
        return "kg/m^4";
    case world::MaterialFieldQuantity::internalEnergy:
        return "J/m^4";
    case world::MaterialFieldQuantity::momentumX:
    case world::MaterialFieldQuantity::momentumY:
    case world::MaterialFieldQuantity::momentumZ:
        return "kg/(m^3 s)";
    }
    throw std::invalid_argument("unknown quantity in gradient evidence");
}

void observeGradients(FieldEvidence& evidence, std::size_t pointCount,
                      std::span<const world::MaterialFieldGradientRange> ranges,
                      std::span<const world::MaterialFieldGradient> gradients) {
    evidence.field("matter.gradientRanges.size", "entries", ranges.size());
    evidence.field("matter.gradients.size", "entries", gradients.size());
    std::size_t next = 0;
    for (std::size_t index = 0; index < ranges.size(); ++index) {
        const auto& [point, offset, count] = ranges[index];
        require(point < pointCount && (index == 0 || ranges[index - 1].point < point) && offset == next && count > 0 &&
                    count <= gradients.size() - next,
                std::format("invalid gradient range {} for point {}", index, point));
        evidence.region = point;
        evidence.member = index;
        evidence.field("matter.gradientRange.point", "index", point);
        evidence.field("matter.gradientRange.offset", "index", offset);
        evidence.field("matter.gradientRange.count", "entries", count);
        for (std::size_t member = 0; member < count; ++member) {
            const auto& [quantity, component, derivative] = gradients[offset + member];
            evidence.member = member;
            evidence.field("matter.gradient.quantity", "enum", static_cast<int>(quantity));
            evidence.field("matter.gradient.component", "key", component);
            evidence.vector("matter.gradient.derivative", gradientUnit(quantity), derivative);
        }
        next += count;
    }
    require(next == gradients.size(), "unreferenced material gradients in S01 evidence");
    evidence.region = evidence.member = 0;
}
} // namespace

FieldEvidence::FieldEvidence(const std::filesystem::path& path, bool record)
    : file(path, std::ios::binary | (record ? std::ios::out | std::ios::trunc : std::ios::in)), stream(file),
      boundary(path.filename().string()), recording(record) {
    require(stream.good(), "cannot open field evidence at " + boundary);
}

FieldEvidence::FieldEvidence(std::iostream& stream, std::string boundaryName, bool record)
    : stream(stream), boundary(std::move(boundaryName)), recording(record) {
}

void FieldEvidence::finish() {
    if (recording) {
        stream.flush();
        if (file.is_open()) {
            file.close();
        }
        require(stream.good(), "cannot finish field evidence at " + boundary);
    } else {
        require(stream.peek() == std::char_traits<char>::eof() && stream.eof(),
                "unexpected extra field evidence at " + boundary);
    }
}

void FieldEvidence::difference(std::string_view name, std::string_view unit, std::string_view actual,
                               std::string_view expected) const {
    throw std::runtime_error(std::format("{} | region {} member {} | {} was {} {}, expected {} {}", boundary, region,
                                         member, name, actual, unit, expected, unit));
}

void FieldEvidence::vector(std::string_view name, std::string_view unit, world::Vector3Double value) {
    const auto& [coordinateX, coordinateY, coordinateZ] = value;
    field(name, unit, coordinateX, ".X");
    field(name, unit, coordinateY, ".Y");
    field(name, unit, coordinateZ, ".Z");
}

void FieldEvidence::seconds(std::string_view name, const simulation::time::ExactSeconds& actual) {
    const auto text = actual.str();
    if (recording) {
        const auto size = text.size();
        stream.write(reinterpret_cast<const char*>(&size), sizeof(size));
        stream.write(text.data(), static_cast<std::streamsize>(text.size()));
    } else {
        std::size_t size = 0;
        stream.read(reinterpret_cast<char*>(&size), sizeof(size));
        require(stream.good() && size <= 4096, "invalid exact seconds evidence at " + boundary);
        std::string expected(size, '\0');
        stream.read(expected.data(), static_cast<std::streamsize>(expected.size()));
        require(stream.good(), "incomplete exact seconds evidence at " + boundary);
        if (text != expected) {
            difference(name, "s", text, expected);
        }
    }
}

void observeTime(FieldEvidence& evidence, const simulation::time::SampleTime& time) {
    const auto& [mode, step, stepCount, elapsedSeconds] = time;
    evidence.field("time.mode", "enum", static_cast<int>(mode));
    evidence.field("time.step", "steps", step);
    evidence.field("time.stepCount", "steps", stepCount);
    evidence.seconds("time.elapsedSeconds", elapsedSeconds);
}

void observeMatter(FieldEvidence& evidence, const world::MatterSnapshot& matter) {
    const auto& [fields, layout, entries] = matter;
    const auto& [revision, extents, componentOffsets, components, internalEnergy, momentumByPoint, gradientRanges,
                 gradients] = *fields;
    evidence.field("matter.revision", "revision", revision);
    const auto& [coverage, cellWidth, maximumReferences] = layout;
    const auto& [lower, upper] = coverage;
    evidence.vector("spatial.coverage.lower", "m", lower);
    evidence.vector("spatial.coverage.upper", "m", upper);
    evidence.field("spatial.cellWidth", "m", cellWidth);
    evidence.field("spatial.maximumReferences", "entries", maximumReferences);
    evidence.field("spatial.entries.size", "entries", entries.size());
    for (std::size_t entry = 0; entry < entries.size(); ++entry) {
        const auto& [cell, point] = entries[entry];
        evidence.region = point;
        for (std::size_t axis = 0; axis < cell.size(); ++axis) {
            evidence.member = entry * cell.size() + axis;
            evidence.field("spatial.cell", "index", cell[axis]);
        }
        evidence.member = entry;
        evidence.field("spatial.point", "index", point);
    }
    evidence.region = evidence.member = 0;
    evidence.field("matter.extents.size", "regions", extents.size());
    evidence.field("matter.components.size", "entries", components.size());
    evidence.field("matter.componentOffsets.size", "entries", componentOffsets.size());
    evidence.field("matter.energy.size", "entries", internalEnergy.size());
    evidence.field("matter.momentum.size", "entries", momentumByPoint.size());
    require(componentOffsets.size() == extents.size() + 1 && componentOffsets.front() == 0 &&
                componentOffsets.back() == components.size() && internalEnergy.size() == extents.size() &&
                momentumByPoint.size() == extents.size(),
            "incomplete S01 evidence");
    std::map<std::uint32_t, world::CompensatedSum> componentTotals;
    world::CompensatedSum energyTotal;
    std::array<world::CompensatedSum, 3> momentumTotal;
    for (std::size_t region = 0; region < extents.size(); ++region) {
        evidence.region = region;
        const auto& [corners] = extents[region];
        for (std::size_t corner = 0; corner < corners.size(); ++corner) {
            evidence.member = corner;
            evidence.vector("matter.corner", "m", corners[corner]);
        }
        evidence.member = 0;
        evidence.field("matter.volume", "m^3", world::materialVolumeCubicMeters(extents[region]));
        evidence.field("matter.componentOffset", "index", componentOffsets[region]);
        for (const auto& [component, kilograms] : world::pointComponents(*fields, region)) {
            evidence.field("matter.component", "key", component);
            evidence.field("matter.componentMass", "kg", kilograms);
            world::accumulate(componentTotals[component], kilograms);
            ++evidence.member;
        }
        evidence.member = 0;
        evidence.field("matter.internalEnergy", "J", internalEnergy[region]);
        world::accumulate(energyTotal, internalEnergy[region]);
        const auto momentum = momentumByPoint[region];
        evidence.vector("matter.momentum", "kg m/s", momentum);
        world::accumulate(momentumTotal[0], momentum.coordinateX);
        world::accumulate(momentumTotal[1], momentum.coordinateY);
        world::accumulate(momentumTotal[2], momentum.coordinateZ);
    }
    evidence.region = evidence.member = 0;
    evidence.field("matter.finalComponentOffset", "index", componentOffsets.back());
    observeGradients(evidence, extents.size(), gradientRanges, gradients);
    for (const auto& [component, amount] : componentTotals) {
        evidence.member = component;
        evidence.field("balance.componentMass", "kg", world::combined(amount));
    }
    evidence.member = 0;
    evidence.field("balance.internalEnergy", "J", world::combined(energyTotal));
    evidence.vector(
        "balance.momentum", "kg m/s",
        {world::combined(momentumTotal[0]), world::combined(momentumTotal[1]), world::combined(momentumTotal[2])});
}
} // namespace derivean::engine::test::planetRestart
