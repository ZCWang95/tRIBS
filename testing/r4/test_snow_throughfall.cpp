#include "src/tHydro/tSnowThroughfall.h"
#include <cassert>

int main() {
    const auto mixed = SnowThroughfall::fromCanopy(5, 8, 2, 0);
    assert(mixed.solid == 3 && mixed.liquid == 5);
    const auto unloadingInRain = SnowThroughfall::fromCanopy(0, 5, 0, 2);
    assert(unloadingInRain.solid == 2 && unloadingInRain.liquid == 5);
    const auto open = SnowThroughfall::fromCanopy(5, 10, 0, 0);
    assert(open.solid == 5 && open.liquid == 5);
    const auto allSnow = SnowThroughfall::fromCanopy(10, 8, 2, 0);
    assert(allSnow.solid == 8 && allSnow.liquid == 0);
}
