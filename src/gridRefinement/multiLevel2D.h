

/** \file
 * Coupling between grids of different refinement level -- header file.
 */

#ifndef MULTI_LEVEL_2D_H
#define MULTI_LEVEL_2D_H

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "multiBlock/multiBlock2D.h"

namespace plb {

class MultiLevel2D {
public:
    // The dynamics dyn must be right for the coarsest instantiated level.
    virtual ~MultiLevel2D() {};

    virtual MultiBlock2D const &getLevel(plint iL) const = 0;
    virtual MultiBlock2D &getLevel(plint iL) = 0;
};

}  // namespace plb

#endif  //  MULTI_LEVEL_2D_H
