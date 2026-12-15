#pragma once
#include "planet-restart/PlanetEvidence.hpp"
#include "planet-run/RecordedModel.hpp"

namespace derivean::engine::test::motionReplay {
using namespace planetChecks;
using planetRun::Status;

inline constexpr std::uint64_t totalSeconds = 4'568'000'000ULL * 31'557'600ULL;
inline constexpr Configuration configuration{
    .seed = 42, .surfaceRefinements = 0, .stepCount = 14'415'511'680'000'000ULL};
static_assert(totalSeconds % configuration.stepCount == 0);
inline constexpr std::uint64_t intervalSeconds = totalSeconds / configuration.stepCount;

using Route = std::vector<Status>;

void observeReport(planetRestart::FieldEvidence& evidence, const simulation::motion::MotionReport& report);
void advance(Status& status, WorkQueue& workers, const std::optional<ExactSeconds>& day = {}, bool entering = false);
Status restore(const Status& saved);
Route observeSingles(const std::filesystem::path& checkpoint = {});
Route serialRoute();
void checkReportedBalance(const Snapshot& before, const Snapshot& after, world::Vector3Double centerVelocity,
                          const std::string& label);
void compareReports(const simulation::motion::MotionReport& expected, const simulation::motion::MotionReport& actual,
                    std::string_view label);
void checkInstant(const Snapshot& snapshot);
void checkInterval(const Snapshot& before, const Snapshot& after, const world::MaterialFields* motionStart = nullptr);
enum class BoundaryScope { instant, interval, fieldsOnly };
void compareBoundary(const Snapshot& expected, const Snapshot& actual, std::string_view label,
                     BoundaryScope scope = BoundaryScope::interval);
void checkDayTime(const Route& route, const std::filesystem::path& path);
void checkDayContinuation(const Status& firstDay, const Snapshot& secondDay);
void checkReceiptComparison(const Snapshot& initial);
void checkPressureLimit();
void checkScheduling(const Snapshot& compression);
void compareDirect(const Snapshot& source, const Snapshot& published, double maximumSeconds);
std::string interceptPressureCut(const Snapshot& source, std::uint64_t cutLimit, bool advanced);
void checkRollback(const Snapshot& fifth, const Snapshot& sixth);
} // namespace derivean::engine::test::motionReplay
