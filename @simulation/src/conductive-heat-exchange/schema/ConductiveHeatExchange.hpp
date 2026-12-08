#pragma once

namespace derivean::simulation::conductiveHeatExchange {

struct ConductiveHeatExchange {
    double firstTemperatureDropKelvin;
    double secondTemperatureDropKelvin;
    double firstToSecondJoulesPerSquareMeter;
};

} // namespace derivean::simulation::conductiveHeatExchange
