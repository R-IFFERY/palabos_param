
#include "gridRefinement/quadtreeGridGenerator.h"

#include <cmath>
#include <cstdio>
#include <limits>

#include "gridRefinement/quadtree.h"
#include "gridRefinement/quadtree.hh"
#include "gridRefinement/quadtreeGridGenerator.hh"
#include "io/parallelIO.h"

namespace plb {
[[maybe_unused]] QuadtreeProcessLoads::QuadtreeProcessLoads(
    plint numProcesses_, plint numCellsPerBlock_, int minLeafLevel_) :
    numProcesses(numProcesses_), numCellsPerBlock(numCellsPerBlock_), minLeafLevel(minLeafLevel_)
{
    PLB_ASSERT(numProcesses > 0)
    PLB_ASSERT(numCellsPerBlock > 0)
    PLB_ASSERT(minLeafLevel >= 0)

    loads.resize(numProcesses, 0);
}

[[maybe_unused]] void QuadtreeProcessLoads::clearLoads()
{
    std::fill(loads.begin(), loads.end(), 0);
}

[[maybe_unused]] void QuadtreeProcessLoads::clearLoad(plint processId)
{
    PLB_ASSERT(processId >= 0 && processId < numProcesses)
    loads[processId] = 0;
}

[[maybe_unused]] plint QuadtreeProcessLoads::getNumProcesses() const
{
    return (numProcesses);
}

[[maybe_unused]] plint QuadtreeProcessLoads::getNumCellsPerBlock() const
{
    return (numCellsPerBlock);
}

[[maybe_unused]] int QuadtreeProcessLoads::getMinLeafLevel() const
{
    return (minLeafLevel);
}

[[maybe_unused]] plint QuadtreeProcessLoads::getLoad(plint processId) const
{
    PLB_ASSERT(processId >= 0 && processId < numProcesses)
    return (loads[processId]);
}

[[maybe_unused]] void QuadtreeProcessLoads::addLoad(plint processId, int level)
{
    PLB_ASSERT(processId >= 0 && processId < numProcesses)
    PLB_ASSERT(level >= minLeafLevel)
    loads[processId] += numCellsPerBlock * util::intTwoToThePower(level - minLeafLevel);
}

[[maybe_unused]] plint QuadtreeProcessLoads::getProcessWithMinLoad() const
{
    /*
    plint minLoad = loads[0];
    plint processId = 0;
    for (plint iProcess = 1; iProcess < numProcesses; iProcess++) {
        plint load = loads[iProcess];
        if (load < minLoad) {
            minLoad = load;
            processId = iProcess;
        }
    }
    return(processId);
    */

    // return((plint) std::distance(loads.begin(), std::min_element(loads.begin(), loads.end())));
    return ((plint)(std::min_element(loads.begin(), loads.end()) - loads.begin()));
}

}  // namespace plb
