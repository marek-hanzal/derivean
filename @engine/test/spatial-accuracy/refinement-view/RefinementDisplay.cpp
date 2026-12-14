#include "RefinementDisplay.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "RefinementDensity.hpp"
#include "RefinementLoad.hpp"
#include "RefinementPeak.hpp"
#include "RefinementReadout.hpp"
#include "RefinementTrial.hpp"
#include "refinement-evidence/schema/ActivityAssessment.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <optional>
#include <ostream>
#include <ranges>
#include <stdexcept>
#include <string_view>
#include <system_error>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using namespace refinementView;

constexpr std::string_view style =
#include "RefinementStyle.html.inc"
    ;
constexpr std::string_view markup =
#include "RefinementMarkup.html.inc"
    ;
constexpr std::string_view charts =
#include "RefinementChart.html.inc"
    ;
constexpr std::string_view interaction =
#include "RefinementInteraction.html.inc"
    ;

template <typename Range, typename Write> void writeArray(std::ostream& output, const Range& values, Write writeValue) {
    output << '[';
    bool first = true;
    for (const auto& value : values) {
        if (!first) {
            output << ',';
        }
        first = false;
        writeValue(value);
    }
    output << ']';
}

void writeOptional(std::ostream& output, std::optional<double> value) {
    if (value) {
        output << *value;
    } else {
        output << "null";
    }
}

std::string_view outcomeName(simulation::refinement::ActivityAssessment result) {
    switch (result) {
    case simulation::refinement::ActivityAssessment::quiet:
        return "keep";
    case simulation::refinement::ActivityAssessment::active:
        return "refine";
    case simulation::refinement::ActivityAssessment::unresolved:
        return "unknown";
    }
    throw std::logic_error("unrecognized S09e display assessment");
}

void writeEvidence(std::ostream& output, const DensityEvidence& evidence) {
    output << R"({"outcome":")" << outcomeName(evidence.assessment) << R"(","lower":)";
    writeOptional(output, evidence.bounds.maximumLower);
    output << R"(,"upper":)";
    writeOptional(output, evidence.bounds.maximumUpper);
    output << '}';
}

void writeVector(std::ostream& output, world::Vector3Double vector) {
    output << '[' << vector.coordinateX << ',' << vector.coordinateY << ',' << vector.coordinateZ << ']';
}

void writeReadings(std::ostream& output, const world::MatterView& source, const ProfileLinear& reference) {
    output << R"("observations":)";
    writeArray(output, coarseCoordinatesMeters, [&](double coordinate) {
        const auto density = densityReading(source, coordinate);
        fixtures::compare(density, 0, 0, "S09e common coarse reading (kg/m^3)");
        output << '[' << coordinate << ',' << density << ']';
    });
    output << R"(,"reference":)";
    const std::array coordinates{0.0, reference[0].coordinateMetres, reference[1].coordinateMetres,
                                 reference[2].coordinateMetres, 1.0};
    writeArray(output, coordinates, [&](double coordinate) {
        output << '[' << coordinate << ',' << readProfileDensity(reference, coordinate) << ']';
    });
}

void writePartition(std::ostream& output, const PartitionMeasurement& measurement) {
    output << R"({"beforePoints":)" << measurement.beforePoints << R"(,"afterPoints":)" << measurement.afterPoints
           << R"(,"retainedBytes":)" << measurement.retainedBytes << R"(,"evaluations":)"
           << measurement.counts.evaluations << R"(,"copiedFieldBytes":)" << measurement.counts.copiedFieldBytes
           << R"(,"peakCandidateBytes":)" << measurement.counts.peakCandidateBytes << R"(,"milliseconds":)"
           << measurement.milliseconds << R"(,"relativeSecond":)" << measurement.relativeSecond
           << R"(,"beforeRevision":)" << measurement.beforeRevision << R"(,"afterRevision":)"
           << measurement.afterRevision << '}';
}

void writeReadout(std::ostream& output, const DensityReadout& readout) {
    output << R"({"queries":)" << readout.queries << R"(,"bound":)" << readout.maximumErrorBound << R"(,"error":)"
           << readout.maximumReferenceError << R"(,"milliseconds":)" << readout.milliseconds << R"(,"cells":)";
    writeArray(output, readout.cells, [&](const DensityCell& cell) {
        output << '[' << cell.lowerMeters << ',' << cell.upperMeters << ',' << cell.density << ',' << cell.depth << ']';
    });
    output << '}';
}

void writePeak(std::ostream& output, double peakMeters) {
    const auto source = densityFixture(peakMeters);
    const auto reference = densityReference(peakMeters);
    output << R"({"peakMeters":)" << peakMeters << ',';
    writeReadings(output, source, reference);
    output << R"(,"models":)";
    writeArray(output, densityTolerances, [&](double tolerance) {
        const auto result = measurePeak(source, reference, tolerance);
        output << R"({"evidence":)";
        writeEvidence(output, densityEvidence(source, tolerance));
        output << R"(,"local":)";
        writeReadout(output, result.readouts.local);
        output << R"(,"uniform":)";
        writeReadout(output, result.readouts.uniform);
        output << R"(,"localPartition":)";
        writePartition(output, result.localPartition);
        output << R"(,"uniformPartition":)";
        writePartition(output, result.uniformPartition);
        output << R"(,"changedFootprints":)";
        writeArray(output, result.changedFootprints, [&](const auto& bounds) {
            output << '[' << bounds[0] << ',' << bounds[1] << ']';
        });
        output << '}';
    });
    output << '}';
}

void writeForce(std::ostream& output, const LoadExperiment& force) {
    output << R"({"bodyBounds":[)" << coarseCoordinatesMeters.front() << ',' << coarseCoordinatesMeters.back()
           << R"(],"loads":)";
    writeArray(output, force.loads, [&](const PrescribedLoad& load) {
        output << R"({"position":)";
        writeVector(output, load.positionMeters);
        output << R"(,"force":)";
        writeVector(output, load.forceNewtons);
        output << '}';
    });
    output << R"(,"resultant":)";
    writeVector(output, force.resultantNewtons);
    output << R"(,"moment":)";
    writeVector(output, force.momentNewtonMeters);
    output << R"(,"peakLoad":)" << force.localPeakNewtons << R"(,"threshold":)" << force.thresholdNewtons
           << R"(,"outcome":")" << outcomeName(force.assessment) << R"(","idle":)";
    writePartition(output, force.idle);
    output << R"(,"loaded":)";
    writePartition(output, force.loaded);
    output << R"(,"released":)";
    writePartition(output, force.released);
    output << '}';
}

void writeDisplayData(std::ostream& output) {
    constexpr double defaultPosition = 0.35;
    constexpr double defaultTolerance = 0.25;
    const auto quiet = densityFixture(std::nullopt);
    const auto peakLimit = densityReference(defaultPosition)[1].densityKilogramsPerCubicMetre;
    output << R"({"defaultPosition":)" << defaultPosition << R"(,"defaultTolerance":)" << defaultTolerance
           << R"(,"axis":{"maximumDensity":)" << peakLimit << R"(,"densityMarks":[0,)" << peakLimit / 2 << ','
           << peakLimit << R"(]},"tolerances":)";
    writeArray(output, densityTolerances, [&](double tolerance) {
        output << tolerance;
    });
    output << R"(,"quiet":{)";
    writeReadings(output, quiet, densityReference(std::nullopt));
    output << R"(,"evidence":)";
    writeArray(output, densityTolerances, [&](double tolerance) {
        const auto evidence = densityEvidence(quiet, tolerance);
        fixtures::require(evidence.assessment == simulation::refinement::ActivityAssessment::quiet,
                          "the certified quiet control must stay coarse");
        writeEvidence(output, evidence);
    });
    output << R"(},"unknownEvidence":)";
    const double witness = std::ranges::max(coarseCoordinatesMeters | std::views::transform([&](double coordinate) {
                                                return densityReading(quiet, coordinate);
                                            }));
    writeArray(output, densityTolerances, [&](double tolerance) {
        const auto evidence = densityEvidence(quiet, tolerance, witness);
        fixtures::require(evidence.assessment == simulation::refinement::ActivityAssessment::unresolved,
                          "isolated samples must not certify quiet");
        writeEvidence(output, evidence);
    });
    output << R"(,"positions":)";
    writeArray(output, peakPositionsMeters, [&](double peakMeters) {
        writePeak(output, peakMeters);
    });
    output << R"(,"force":)";
    writeForce(output, measureLoad(quiet));
    output << '}';
}
} // namespace

bool checkRefinementDisplay() try {
    const std::filesystem::path destination = ".out/spatial-accuracy/refinement.html";
    std::filesystem::create_directories(destination.parent_path());
    auto temporary = destination;
    temporary += ".pending";
    try {
        std::ofstream page;
        page.exceptions(std::ios::failbit | std::ios::badbit);
        page.imbue(std::locale::classic());
        page.open(temporary, std::ios::binary | std::ios::trunc);
        page << style << markup << std::setprecision(std::numeric_limits<double>::max_digits10);
        writeDisplayData(page);
        page << charts << interaction;
        page.close();
        std::filesystem::rename(temporary, destination);
    } catch (...) {
        std::error_code cleanup;
        std::filesystem::remove(temporary, cleanup);
        throw;
    }
    std::printf("refinement display: %s\n", std::filesystem::absolute(destination).string().c_str());
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "refinement display failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
