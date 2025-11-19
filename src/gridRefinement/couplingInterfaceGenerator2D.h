

/** \file
 * Coupling between grids of different refinement level -- header file.
 */

#ifndef COUPLING_INTERFACE_GENERATOR_2D_H
#define COUPLING_INTERFACE_GENERATOR_2D_H

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/boxLogic2D.h"
#include "gridRefinement/multiLevel2D.h"
#include "gridRefinement/quadtreeGridStructure.h"
#include "multiBlock/group2D.h"
#include "multiBlock/multiBlockLattice2D.h"
#include "multiBlock/multiContainerBlock2D.h"
#include "multiBlock/multiDataField2D.h"

namespace plb {

class CouplingInterfaces2D {
public:
    [[maybe_unused]] CouplingInterfaces2D(
        QuadtreeGridStructure const &qgs_, int level_, int overlapWidth);

    [[maybe_unused]] void writeInterfaces(double dx, const Array<double, 2> &pos) const;

    // coarse to fine interfaces
    std::vector<boxLogic2D::DirectedEdge> const &getCtoFext_cu() const
    {
        return coarseToFineEdgesCoarseUnitsExtended;
    }
    std::vector<Box2D> boxCtoFext_cu() const
    {
        std::vector<Box2D> result(coarseToFineEdgesCoarseUnitsExtended.size());
        for (pluint i = 0; i < coarseToFineEdgesCoarseUnitsExtended.size(); ++i) {
            result[i] = coarseToFineEdgesCoarseUnitsExtended[i].bb;
        }
        return result;
    }
    std::vector<boxLogic2D::DirectedEdge> const &getCtoFedges_cu() const
    {
        return coarseToFineEdgesCoarseUnits;
    }

    std::vector<boxLogic2D::DirectedCorner> const &getCtoFbulkCorners_cu() const
    {
        return coarseToFineCornersCoarseUnits;
    }

    std::vector<boxLogic2D::DirectedCorner> const &getCtoFboundaryCorners_cu() const
    {
        return coarseToFineBoundaryCornersCoarseUnits;
    }
    std::vector<boxLogic2D::Edge> const &getCtoFint_fu() const
    {
        return coarseToFineEdgesFineUnits;
    }
    std::vector<Box2D> boxCtoFint_fu() const
    {
        std::vector<Box2D> result(coarseToFineEdgesFineUnits.size());
        for (pluint i = 0; i < coarseToFineEdgesFineUnits.size(); ++i) {
            result[i] = coarseToFineEdgesFineUnits[i].bb;
        }
        return result;
    }

    // fine to coarse interfaces
    std::vector<Box2D> const &getFtoCint_fu() const
    {
        return fineToCoarseEdgesFineUnits;
    }
    std::vector<boxLogic2D::Edge> const &getFtoCint_cu() const
    {
        return fineToCoarseEdgesCoarseUnits;
    }
    std::vector<Box2D> boxFtoCint_cu() const
    {
        std::vector<Box2D> result(fineToCoarseEdgesCoarseUnits.size());
        for (pluint i = 0; i < fineToCoarseEdgesCoarseUnits.size(); ++i) {
            result[i] = fineToCoarseEdgesCoarseUnits[i].bb;
        }
        return result;
    }

    std::vector<boxLogic2D::Corner> const &getFtoCboundaryCorners_cu() const
    {
        return fineToCoarseBoundaryCornersCoarseUnits;
    }
    std::vector<Box2D> boxFtoCboundaryCorners_cu() const
    {
        std::vector<Box2D> result(fineToCoarseBoundaryCornersCoarseUnits.size());
        for (pluint i = 0; i < fineToCoarseBoundaryCornersCoarseUnits.size(); ++i) {
            result[i] = fineToCoarseBoundaryCornersCoarseUnits[i].bb;
        }
        return result;
    }

private:
    QuadtreeGridStructure const &qgs;
    int level;

private:
    std::vector<boxLogic2D::Edge>
        coarseToFineEdgesFineUnits;  // used for recompose of fine interface
    std::vector<boxLogic2D::DirectedEdge>
        coarseToFineEdgesCoarseUnits;  // used for interpolation Processing Functionals (PF)

    std::vector<boxLogic2D::DirectedCorner>
        coarseToFineCornersCoarseUnits;  // used for interpolation PF
    std::vector<boxLogic2D::DirectedEdge>
        coarseToFineEdgesCoarseUnitsExtended;       // used for decompose of coarse interface
    std::vector<Box2D> fineToCoarseEdgesFineUnits;  // used for decompose of fine interfare
    std::vector<boxLogic2D::Edge>
        fineToCoarseEdgesCoarseUnits;  // used for filtering and recompose of coarse interface

    std::vector<boxLogic2D::DirectedCorner>
        coarseToFineBoundaryCornersCoarseUnits;  // special inepolation for BC corner
    std::vector<boxLogic2D::Corner>
        fineToCoarseBoundaryCornersCoarseUnits;  // used for interpolation PF
};

// This class conatins a grid level. A locally refined grid usually contains many of these
// grid levels.
template <typename T, template <typename U> class Descriptor>
class GridLevelContainer2D {
public:
    GridLevelContainer2D(
        Dynamics<T, Descriptor> *dyn_, const QuadtreeGridStructure &qgs, plint order_, plint level_,
        bool xPeriodic_, bool yPeriodic_);
    GridLevelContainer2D(std::vector<Group2D *> &groups, plint order_, plint level_);

    ~GridLevelContainer2D();

    MultiContainerBlock2D &getDataProcessors()
    {
        return *dataProcessors;
    }
    MultiBlockLattice2D<T, Descriptor> &getLattice() const
    {
        return *lattice;
    }
    MultiNTensorField2D<T> &getDecomposedT0() const
    {
        return *decomposed_t0;
    }
    MultiNTensorField2D<T> &getDecomposedT12() const
    {
        return *decomposed_t12;
    }
    MultiNTensorField2D<T> &getDecomposedT1() const
    {
        return *decomposed_t1;
    }
    MultiNTensorField2D<T> &getDecomposedFine() const
    {
        return *decomposed_fine;
    }
    std::vector<MultiBlock2D *> &getDecomposedContainer()
    {
        return decomposedContainer;
    }

    plint getParity() const
    {
        return parity;
    }

    void swapTimeSteps()
    {
        std::swap(decomposed_t0, decomposed_t1);
        std::swap(decomposedContainer[0], decomposedContainer[1]);
        parity = 1 - parity;
    }

    plint const &getOrder() const
    {
        return order;
    }

private:
    GridLevelContainer2D(GridLevelContainer2D<T, Descriptor> const &rhs);
    GridLevelContainer2D<T, Descriptor> &operator=(GridLevelContainer2D<T, Descriptor> const &rhs);
    void swap(GridLevelContainer2D<T, Descriptor> &rhs);

private:
    Dynamics<T, Descriptor> *dyn;
    plint order, level, numVariables;

private:
    MultiContainerBlock2D *dataProcessors;
    MultiBlockLattice2D<T, Descriptor> *lattice;
    MultiNTensorField2D<T> *decomposed_t0, *decomposed_t12, *decomposed_t1, *decomposed_fine;
    std::vector<MultiBlock2D *> decomposedContainer;
    plint parity;
    bool owned;
};

// Contains all the necessary information for a complete grid refined lattice.
template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
class MultiLevelCoupling2D : public MultiLevel2D {
public:
    // The dynamics dyn must be right for the coarsest instantiated level.
    MultiLevelCoupling2D(
        QuadtreeGridStructure &qgs_, Dynamics<T, Descriptor> *dyn_, plint order_,
        plint overlapWidth_ = 1, bool filterAll_ = true, bool xPeriodic_ = false,
        bool yPeriodic_ = false);
    MultiLevelCoupling2D(MultiLevelCoupling2D<T, Descriptor, Engine> const &rhs);
    MultiLevelCoupling2D<T, Descriptor, Engine> &operator=(
        MultiLevelCoupling2D<T, Descriptor, Engine> const &rhs);
    void swap(MultiLevelCoupling2D<T, Descriptor, Engine> &rhs);
    ~MultiLevelCoupling2D();

    void initialize();

    void writeInterfaces(double dx, const Array<double, 2> &pos) const
    {
        for (plint iL = 0; iL < (plint)couplings.size(); ++iL) {
            couplings[iL]->writeInterfaces(dx, pos);
        }
    }

    void collideAndStream(
        plint iL, std::map<plint, bool> const &useExecuteInternalProcessors,
        std::vector<plint> const &extProcIds, bool computeStats, plint statsId,
        std::vector<std::vector<plint> > const &ids,
        std::vector<std::vector<std::vector<T> > > &results);

    virtual MultiBlockLattice2D<T, Descriptor> const &getLevel(plint iL) const
    {
        PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
        return gridLevels[iL]->getLattice();
    }

    virtual MultiBlockLattice2D<T, Descriptor> &getLevel(plint iL)
    {
        PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
        return gridLevels[iL]->getLattice();
    }

    GridLevelContainer2D<T, Descriptor> const &getGridLevelContainer(plint iL) const
    {
        PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
        return *gridLevels[iL];
    }

    GridLevelContainer2D<T, Descriptor> &getGridLevelContainer(plint iL)
    {
        PLB_ASSERT(iL <= getNumLevels() && iL >= 0)
        return *gridLevels[iL];
    }

    plint getNumLevels() const
    {
        return qgs.getNumLevels();
    }

    plint const &getOrder() const
    {
        return order;
    }

    QuadtreeGridStructure const &getQgs() const
    {
        return qgs;
    }

    void initializeTensorFields();

private:
    void generateLevelsAndCouplingInterfaces(bool xPeriodic, bool yPeriodic);
    void integrateProcessingFunctionals();
    void integrateProcessingFunctionals(plint iL);
    void integrateCopyAndSpatialInterpolation(
        MultiNTensorField2D<T> &cTensor, MultiNTensorField2D<T> &fTensor,
        CouplingInterfaces2D &coupling, plint numExec);

private:
    QuadtreeGridStructure qgs;
    Dynamics<T, Descriptor> *dyn;
    plint order;
    plint overlapWidth;

private:
    std::vector<GridLevelContainer2D<T, Descriptor> *> gridLevels;
    std::vector<CouplingInterfaces2D *> couplings;
    bool filterAll;
};

}  // namespace plb

#endif  // COUPLING_INTERFACE_GENERATOR_2D_H
