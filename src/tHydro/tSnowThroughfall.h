#pragma once

#include <algorithm>

// Cell-averaged water-equivalent rates reaching the ground pack (mm/hr).
struct SnowThroughfall {
    double solid;
    double liquid;

    static SnowThroughfall fromCanopy(double snowfall, double netPrecipitation,
                                      double interceptedSnow, double unloadedSnow) {
        // Rain interception can reduce net throughfall below a trace snowfall.
        const double freshSnow = std::clamp(snowfall - interceptedSnow, 0.0,
                                            std::max(0.0, netPrecipitation));
        return {freshSnow + unloadedSnow, netPrecipitation - freshSnow};
    }
};
