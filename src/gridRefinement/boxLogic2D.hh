
#ifndef BOX_LOGIC_2D_HH
#define BOX_LOGIC_2D_HH

#include <algorithm>
#include <string>
#include <vector>

#include "core/array.h"
#include "core/geometry2D.h"
#include "core/globalDefs.h"
#include "gridRefinement/boxLogic2D.h"
#include "gridRefinement/quadtree.h"
#include "offLattice/triangleSetGenerator.h"

namespace plb {

namespace boxLogic2D {

typedef QuadtreeTables QT;

// does a vector of boxes have two identical boxes?
// if the size of the box is of 1, then an exception can be made
template <class Boundary>
bool containsDuplicates(const std::vector<Boundary> &boxes, bool exceptSizeOne)
{
    for (plint iA = 0; iA < (plint)boxes.size(); ++iA) {
        Boundary localBox = boxes[iA];
        for (plint iB = iA + 1; iB < (plint)boxes.size(); ++iB) {
            if (localBox == boxes[iB]) {
                if (!(exceptSizeOne && (localBox.nCells() == 1))) {
                    std::cerr << "localBox = " << localBox.toStr() << std::endl;
                    std::cerr << "boxes[" << iB << "] = " << boxes[iB].toStr() << std::endl;
                    return true;
                }
            }
        }
    }
    return false;
}

// does a vector of boxes have no two identical boxes?
template <class Box>
bool containsNoDuplicates(const std::vector<Box> &boxes, bool exceptSizeOne)
{
    return !containsDuplicates<Box>(boxes, exceptSizeOne);
}

template <class Surf>
std::vector<Surf> merge(const std::vector<Surf> &origBoxes)
{
    std::vector<Surf> result = origBoxes;

    plint size = 0;
    while (size != (plint)result.size()) {
        size = (plint)result.size();
        for (plint iA = 0; iA < (plint)result.size(); ++iA) {
            for (plint iB = iA + 1; iB < (plint)result.size(); ++iB) {
                bool merged = merge(result[iA], result[iB]);
                if (merged) {
                    result.erase(result.begin() + iB);
                    iB -= 1;
                }
            }
        }
    }

    return result;
}

}  // namespace boxLogic2D

}  // namespace plb

#endif  // BOX_LOGIC_2D_HH
