
/** \file
 * Helper functions for domain initialization -- header file.
 */
#ifndef GRID_REFINEMENT_FUNCTIONAL_2D_H
#define GRID_REFINEMENT_FUNCTIONAL_2D_H

#include "atomicBlock/dataProcessingFunctional2D.h"
#include "core/globalDefs.h"

namespace plb {

/* *************** PART I ******************************************** */
/* *************** Analysis of the block-lattice ********************* */
/* ******************************************************************* */

template <typename T>
class TemporalInterpolationFunctional2D : public BoxProcessingFunctional2D {
public:
    virtual void processGenericBlocks(Box2D domain, std::vector<AtomicBlock2D *> fields);
    virtual TemporalInterpolationFunctional2D<T> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;
};

template <typename T>
class CopyAndSpatialInterpolationEdgeFunctional2D : public BoxProcessingFunctional2D_NN<T, T> {
public:
    CopyAndSpatialInterpolationEdgeFunctional2D(plint direction_);

    virtual void process(Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor);
    virtual CopyAndSpatialInterpolationEdgeFunctional2D<T> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

private:
    plint direction;
};

template <typename T>
class CopyAndSpatialInterpolationCornerFunctional2D : public BoxProcessingFunctional2D_NN<T, T> {
public:
    CopyAndSpatialInterpolationCornerFunctional2D(plint direction_, plint orientOne_);

    virtual void process(Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor);
    virtual CopyAndSpatialInterpolationCornerFunctional2D<T> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

private:
    /* Direction is 0 for the interface parallel to the X
     * axis and 1 for parallel in the Y axis. Orientation is -1 for negative in the axis xComp
     * +1 is for positive in the axis xComp. **/
    plint direction, orientOne;
};

template <typename T>
class CopyAndSpatialInterpolationBoundaryCornerFunctional2D :
    public BoxProcessingFunctional2D_NN<T, T> {
public:
    CopyAndSpatialInterpolationBoundaryCornerFunctional2D(plint direction_, plint orientOne_);

    virtual void process(Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor);
    virtual CopyAndSpatialInterpolationBoundaryCornerFunctional2D<T> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

private:
    /* Direction is 0 for the interface parallel to the X
     * axis, 1 for parallel in the Y axis, 2 for parallel in the Y axis. Orientation is -1 for
     * negative in the axis xComp +1 is for positive in the axis xComp. **/
    plint direction, orientOne;
};

template <typename T, template <typename U> class Descriptor>
class CopyAndFilterNonEquilibriumFunctional2D : public BoxProcessingFunctional2D_NN<T, T> {
public:
    CopyAndFilterNonEquilibriumFunctional2D(bool filterAll = true);
    virtual void process(Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor);
    virtual CopyAndFilterNonEquilibriumFunctional2D<T, Descriptor> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

private:
    plint minIndexFilter;
};

template <typename T, template <typename U> class Descriptor>
class CopyAndSelectiveFilterNonEquilibriumFunctional2D : public BoxProcessingFunctional2D_NN<T, T> {
public:
    CopyAndSelectiveFilterNonEquilibriumFunctional2D(T sigma_, bool filterAll = true);
    virtual void process(Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor);
    virtual CopyAndSelectiveFilterNonEquilibriumFunctional2D<T, Descriptor> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;

private:
    T sigma;
    plint minIndexFilter;
    Array<int, 2> c;
    Array<T, 2> d;
};

template <typename T, template <typename U> class Descriptor>
class CopyFunctional2D : public BoxProcessingFunctional2D_NN<T, T> {
public:
    virtual void process(Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor);
    virtual CopyFunctional2D<T, Descriptor> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
};

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
class DecomposeAndRescaleFunctional2D : public BoxProcessingFunctional2D_LN<T, Descriptor, T> {
public:
    DecomposeAndRescaleFunctional2D(T xDt_, T xDxInv_, plint order_);

    virtual void process(
        Box2D domain, BlockLattice2D<T, Descriptor> &lattice, NTensorField2D<T> &tensor);
    virtual DecomposeAndRescaleFunctional2D<T, Descriptor, Engine> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;

private:
    T xDt, xDxInv;
    plint order;
};

template <typename T, template <typename U> class Descriptor>
class RecomposeFunctional2D : public BoxProcessingFunctional2D_LN<T, Descriptor, T> {
public:
    RecomposeFunctional2D(plint order_);

    virtual void process(
        Box2D domain, BlockLattice2D<T, Descriptor> &lattice, NTensorField2D<T> &tensor);
    virtual RecomposeFunctional2D<T, Descriptor> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;

private:
    plint order;
};

}  // namespace plb

#endif  // GRID_REFINEMENT_FUNCTIONAL_2D_H
