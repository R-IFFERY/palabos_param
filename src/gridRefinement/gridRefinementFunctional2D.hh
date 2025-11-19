
/** \file
 * Helper functions for domain initialization -- header file.
 */
#ifndef GRID_REFINEMENT_FUNCTIONAL_2D_HH
#define GRID_REFINEMENT_FUNCTIONAL_2D_HH

#include <cmath>
#include <limits>

#include "atomicBlock/atomicBlock2D.h"
#include "atomicBlock/blockLattice2D.h"
#include "atomicBlock/dataField2D.h"
#include "core/plbDebug.h"
#include "core/util.h"
#include "finiteDifference/fdStencils1D.h"
#include "finiteDifference/fdStencils2D.h"
#include "latticeBoltzmann/nearestNeighborLattices2D.h"
#include "gridRefinement/gridRefinementFunctional2D.h"
#include "core/plbTimer.h"
namespace plb {

/* *************** PART I ******************************************** */
/* *************** Analysis of the block-lattice ********************* */
/* ******************************************************************* */

template <typename T>
class DirectedInterpolation1D {
public:
    virtual ~DirectedInterpolation1D() {};

    virtual void interp(
        const NTensorField2D<T> &cTensor, plint iX, plint iY, NTensorField2D<T> &fTensor, plint fX,
        plint fY) = 0;
};

// Interpolation is made on a X-directed edge
template <typename T>
class Xinterpolation1D : public DirectedInterpolation1D<T> {
public:
    Xinterpolation1D<T>() : DirectedInterpolation1D<T>()
    {
        dOne = 1;
    }

    Xinterpolation1D(plint orientationOne_) : DirectedInterpolation1D<T>(), dOne(-orientationOne_)
    {
        dOne = (dOne == 0) ? +1 : dOne;
        PLB_PRECONDITION(dOne == -1 || dOne == +1)
    }

    virtual void interp(
        const NTensorField2D<T> &cTensor, plint iX, plint iY, NTensorField2D<T> &fTensor, plint fX,
        plint fY)
    {
        //         pcout << "IN INTERPOLATOR = " << iX << " " << iY << " " << fX << " "
        //         << fY << " "  << std::endl; pcout << "POSITIONS = (" << fY+dOne << ")." <<
        //         std::endl;

        plint nDim = cTensor.getNdim();
        for (plint iA = 0; iA < nDim; ++iA) {
            T a_m2 = cTensor.get(iX, iY - dOne)[iA];
            T a_m1 = cTensor.get(iX, iY)[iA];
            T a_p1 = cTensor.get(iX, iY + dOne)[iA];
            T a_p2 = cTensor.get(iX, iY + 2 * dOne)[iA];

            fTensor.get(fX, fY)[iA] = cTensor.get(iX, iY)[iA];

            fTensor.get(fX, fY + dOne)[iA] = fd::centralFourPointsInterp(a_m2, a_m1, a_p1, a_p2);
        }
    }

private:
    plint dOne;
};

// Interpolation is made on a X-directed edge, corner is interpolated with 3 points
template <typename T>
class XinterpolationCorner1D : public DirectedInterpolation1D<T> {
public:
    XinterpolationCorner1D() : DirectedInterpolation1D<T>()
    {
        dOne = 1;
    }

    XinterpolationCorner1D(plint orientationOne_) :
        DirectedInterpolation1D<T>(), dOne(-orientationOne_)
    {
        if (dOne == 0)
            dOne = 1;
    }

    virtual void interp(
        const NTensorField2D<T> &cTensor, plint iX, plint iY, NTensorField2D<T> &fTensor, plint fX,
        plint fY)
    {
        plint nDim = cTensor.getNdim();
        for (plint iA = 0; iA < nDim; ++iA) {
            T a_m1 = cTensor.get(iX, iY)[iA];
            T a_p1 = cTensor.get(iX, iY + dOne)[iA];
            T a_p2 = cTensor.get(iX, iY + 2 * dOne)[iA];

            fTensor.get(fX, fY)[iA] = cTensor.get(iX, iY)[iA];

            fTensor.get(fX, fY + dOne)[iA] = fd::cornerThreePointsInterp(a_m1, a_p1, a_p2);
        }
    }

private:
    plint dOne;
};

// Interpolation is made on a Y-directed edge
template <typename T>
class Yinterpolation1D : public DirectedInterpolation1D<T> {
public:
    Yinterpolation1D<T>() : DirectedInterpolation1D<T>()
    {
        dOne = 1;
    }

    Yinterpolation1D(plint orientationOne_) : DirectedInterpolation1D<T>(), dOne(-orientationOne_)
    {
        dOne = (dOne == 0) ? +1 : dOne;
        PLB_PRECONDITION(dOne == -1 || dOne == +1)
    }

    virtual void interp(
        const NTensorField2D<T> &cTensor, plint iX, plint iY, NTensorField2D<T> &fTensor, plint fX,
        plint fY)
    {
        //         pcout << "IN INTERPOLATOR = " << iX << " " << iY << " " << fX << " "
        //         << fY << " "  << std::endl; pcout << "POSITIONS = (" << fY+dOne << ")." <<
        //         std::endl;

        plint nDim = cTensor.getNdim();
        for (plint iA = 0; iA < nDim; ++iA) {
            T a_m2 = cTensor.get(iX - dOne, iY)[iA];
            T a_m1 = cTensor.get(iX, iY)[iA];
            T a_p1 = cTensor.get(iX + dOne, iY)[iA];
            T a_p2 = cTensor.get(iX + 2 * dOne, iY)[iA];

            fTensor.get(fX, fY)[iA] = cTensor.get(iX, iY)[iA];
            fTensor.get(fX + dOne, fY)[iA] = fd::centralFourPointsInterp(a_m2, a_m1, a_p1, a_p2);
        }
    }

private:
    plint dOne;
};

// Interpolation is made on a Y-directed edge, corner is interpolated with 3 points
template <typename T>
class YinterpolationCorner1D : public DirectedInterpolation1D<T> {
public:
    YinterpolationCorner1D() : DirectedInterpolation1D<T>()
    {
        dOne = 1;
    }

    YinterpolationCorner1D(plint orientationOne_) :
        DirectedInterpolation1D<T>(), dOne(-orientationOne_)
    {
        if (dOne == 0)
            dOne = 1;
    }

    virtual void interp(
        const NTensorField2D<T> &cTensor, plint iX, plint iY, NTensorField2D<T> &fTensor, plint fX,
        plint fY)
    {
        plint nDim = cTensor.getNdim();
        for (plint iA = 0; iA < nDim; ++iA) {
            T a_m1 = cTensor.get(iX, iY)[iA];
            T a_p1 = cTensor.get(iX + dOne, iY)[iA];
            T a_p2 = cTensor.get(iX + 2 * dOne, iY)[iA];

            fTensor.get(fX, fY)[iA] = cTensor.get(iX, iY)[iA];

            fTensor.get(fX + dOne, fY)[iA] = fd::cornerThreePointsInterp(a_m1, a_p1, a_p2);
        }
    }

private:
    plint dOne;
};

// =================== TemporalInterpolationFunctional2D =================== //
template <typename T>
void TemporalInterpolationFunctional2D<T>::processGenericBlocks(
    Box2D domain, std::vector<AtomicBlock2D *> fields)
{
    global::timer("gr_only_time").start();

    NTensorField2D<T> &tensor_t0 = *dynamic_cast<NTensorField2D<T> *>(fields[0]);
    NTensorField2D<T> &tensor_t1 = *dynamic_cast<NTensorField2D<T> *>(fields[1]);
    NTensorField2D<T> &tensor = *dynamic_cast<NTensorField2D<T> *>(fields[2]);

    PLB_PRECONDITION(tensor_t0.getNdim() == tensor_t1.getNdim())
    PLB_PRECONDITION(tensor_t0.getNdim() == tensor.getNdim())
    PLB_PRECONDITION(tensor_t1.getNdim() == tensor.getNdim())

    plint nDim = tensor_t0.getNdim();
    Dot2D offset_t1 = computeRelativeDisplacement(tensor_t0, tensor_t1);
    Dot2D offset = computeRelativeDisplacement(tensor_t0, tensor);

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint oX = iX + offset.x;
        plint tX = iX + offset_t1.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint oY = iY + offset.y;
            plint tY = iY + offset_t1.y;
            // Linear interpolation in time ((t0+t1)/2)
            for (plint iA = 0; iA < nDim; ++iA) {
                tensor.get(oX, oY)[iA] =
                    (tensor_t0.get(iX, iY)[iA] + tensor_t1.get(tX, tY)[iA]) * (T)0.5;
            }
        }
    }
    global::timer("gr_only_time").stop();
}

template <typename T>
TemporalInterpolationFunctional2D<T> *TemporalInterpolationFunctional2D<T>::clone() const
{
    return new TemporalInterpolationFunctional2D<T>(*this);
}

template <typename T>
void TemporalInterpolationFunctional2D<T>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::nothing;
    modified[2] = modif::staticVariables;
}

template <typename T>
BlockDomain::DomainT TemporalInterpolationFunctional2D<T>::appliesTo() const
{
    return BlockDomain::bulkAndEnvelope;
}

// ============== CopyAndSpatialInterpolationEdgeFunctional2D ============== //

template <typename T>
CopyAndSpatialInterpolationEdgeFunctional2D<T>::CopyAndSpatialInterpolationEdgeFunctional2D(
    plint direction_) :
    direction(direction_)
{
    PLB_PRECONDITION(direction == 0 || direction == 1)
}

template <typename T>
void CopyAndSpatialInterpolationEdgeFunctional2D<T>::process(
    Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor)
{
    global::timer("gr_only_interp").start();

    PLB_PRECONDITION(domain.x0 == domain.x1 || domain.y0 == domain.y1)
    PLB_PRECONDITION(cTensor.getNdim() == fTensor.getNdim())

    DirectedInterpolation1D<T> *interpolator = 0;
    if (direction == 0) {
        interpolator = new Xinterpolation1D<T>();
    } else if (direction == 1) {
        interpolator = new Yinterpolation1D<T>();
    } else {
        PLB_ASSERT(false)
    }

    Dot2D coarsePos = cTensor.getLocation();
    Dot2D finePos = fTensor.getLocation();

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint fX = 2 * (iX + coarsePos.x) - finePos.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint fY = 2 * (iY + coarsePos.y) - finePos.y;
            interpolator->interp(cTensor, iX, iY, fTensor, fX, fY);
        }
    }
    delete interpolator;
    global::timer("gr_only_interp").start();
}

template <typename T>
CopyAndSpatialInterpolationEdgeFunctional2D<T>
    *CopyAndSpatialInterpolationEdgeFunctional2D<T>::clone() const
{
    return new CopyAndSpatialInterpolationEdgeFunctional2D<T>(*this);
}

template <typename T>
void CopyAndSpatialInterpolationEdgeFunctional2D<T>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

// ============== CopyAndSpatialInterpolationCornerFunctional2D ============== //

template <typename T>
CopyAndSpatialInterpolationCornerFunctional2D<T>::CopyAndSpatialInterpolationCornerFunctional2D(
    plint direction_, plint orientOne_) :
    direction(direction_), orientOne(orientOne_)
{
    PLB_PRECONDITION(direction == 0 || direction == 1)
    PLB_PRECONDITION(orientOne == +1 || (orientOne == -1))
}

template <typename T>
void CopyAndSpatialInterpolationCornerFunctional2D<T>::process(
    Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor)
{
    PLB_PRECONDITION(domain.x0 == domain.x1 && domain.y0 == domain.y1)
    PLB_PRECONDITION(cTensor.getNdim() == fTensor.getNdim())

    global::timer("gr_only_interp").start();

    Dot2D coarsePos = cTensor.getLocation();
    Dot2D finePos = fTensor.getLocation();

    DirectedInterpolation1D<T> *interpolator = 0;
    if (direction == 0) {
        interpolator = new Xinterpolation1D<T>(orientOne);
    } else if (direction == 1) {
        interpolator = new Yinterpolation1D<T>(orientOne);
    } else {
        PLB_ASSERT(false)
    }

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint fX = 2 * (iX + coarsePos.x) - finePos.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint fY = 2 * (iY + coarsePos.y) - finePos.y;
            interpolator->interp(cTensor, iX, iY, fTensor, fX, fY);
        }
    }

    delete interpolator;

    global::timer("gr_only_interp").stop();
}

template <typename T>
CopyAndSpatialInterpolationCornerFunctional2D<T>
    *CopyAndSpatialInterpolationCornerFunctional2D<T>::clone() const
{
    return new CopyAndSpatialInterpolationCornerFunctional2D<T>(*this);
}

template <typename T>
void CopyAndSpatialInterpolationCornerFunctional2D<T>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

// ============== CopyAndSpatialInterpolationBoundaryCornerFunctional3D ============== //

template <typename T>
CopyAndSpatialInterpolationBoundaryCornerFunctional2D<
    T>::CopyAndSpatialInterpolationBoundaryCornerFunctional2D(plint direction_, plint orientOne_) :
    direction(direction_), orientOne(orientOne_)
{ }

template <typename T>
void CopyAndSpatialInterpolationBoundaryCornerFunctional2D<T>::process(
    Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor)
{
    global::timer("gr_only_interp").start();
    PLB_PRECONDITION(domain.x0 == domain.x1 && domain.y0 == domain.y1)
    PLB_PRECONDITION(cTensor.getNdim() == fTensor.getNdim())

    Dot2D coarsePos = cTensor.getLocation();
    Dot2D finePos = fTensor.getLocation();

    DirectedInterpolation1D<T> *interpolator = 0;
    if (direction == 0) {
        interpolator = new XinterpolationCorner1D<T>(orientOne);
    } else if (direction == 1) {
        interpolator = new YinterpolationCorner1D<T>(orientOne);

    } else {
        PLB_ASSERT(false)
    }

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint fX = 2 * (iX + coarsePos.x) - finePos.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint fY = 2 * (iY + coarsePos.y) - finePos.y;
            interpolator->interp(cTensor, iX, iY, fTensor, fX, fY);
        }
    }
    delete interpolator;
    global::timer("gr_only_interp").stop();
}

template <typename T>
CopyAndSpatialInterpolationBoundaryCornerFunctional2D<T>
    *CopyAndSpatialInterpolationBoundaryCornerFunctional2D<T>::clone() const
{
    return new CopyAndSpatialInterpolationBoundaryCornerFunctional2D<T>(*this);
}

template <typename T>
void CopyAndSpatialInterpolationBoundaryCornerFunctional2D<T>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

// ============== CopyAndFilterNonEquilibriumFunctional2D ============== //

template <typename T, template <typename U> class Descriptor>
CopyAndFilterNonEquilibriumFunctional2D<T, Descriptor>::CopyAndFilterNonEquilibriumFunctional2D(
    bool filterAll)
{
    minIndexFilter = filterAll ? 0 : 1 + Descriptor<T>::d;
}

template <typename T, template <typename U> class Descriptor>
void CopyAndFilterNonEquilibriumFunctional2D<T, Descriptor>::process(
    Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor)
{
    global::timer("gr_only_filter").start();
    using namespace descriptors;
    PLB_PRECONDITION(cTensor.getNdim() == fTensor.getNdim())

    plint nDim = cTensor.getNdim();

    Dot2D coarsePos = cTensor.getLocation();
    Dot2D finePos = fTensor.getLocation();

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint fX = 2 * (iX + coarsePos.x) - finePos.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint fY = 2 * (iY + coarsePos.y) - finePos.y;

            for (plint iA = 0; iA < minIndexFilter; ++iA) {
                cTensor.get(iX, iY)[iA] =
                    fTensor.get(fX, fY)[iA];  // rho and u may not be filtered (only copied)
            }
            for (plint iA = minIndexFilter; iA < nDim - Descriptor<T>::ExternalField::numScalars;
                 ++iA) {
                cTensor.get(iX, iY)[iA] = fTensor.get(fX, fY)[iA];
                for (plint iPop = 1; iPop < D2Q9Descriptor<T>::q; ++iPop) {
                    plint nextX = fX + D2Q9Descriptor<T>::c[iPop][0];
                    plint nextY = fY + D2Q9Descriptor<T>::c[iPop][1];
                    cTensor.get(iX, iY)[iA] += fTensor.get(nextX, nextY)[iA];
                }
                cTensor.get(iX, iY)[iA] /= (T)D2Q9Descriptor<T>::q;
            }

            for (plint iA = nDim - Descriptor<T>::ExternalField::numScalars; iA < nDim; ++iA) {
                cTensor.get(iX, iY)[iA] =
                    fTensor.get(fX, fY)[iA];  // rho and u may not be filtered (only copied)
            }
        }
    }
    global::timer("gr_only_filter").stop();
}

template <typename T, template <typename U> class Descriptor>
CopyAndFilterNonEquilibriumFunctional2D<T, Descriptor>
    *CopyAndFilterNonEquilibriumFunctional2D<T, Descriptor>::clone() const
{
    return new CopyAndFilterNonEquilibriumFunctional2D<T, Descriptor>(*this);
}

template <typename T, template <typename U> class Descriptor>
void CopyAndFilterNonEquilibriumFunctional2D<T, Descriptor>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::staticVariables;
    modified[1] = modif::nothing;
}

//// ============== CopyAndSelectiveFilterNonEquilibriumFunctional2D ============== //
//
// template <typename T, template <typename U> class Descriptor>
// CopyAndSelectiveFilterNonEquilibriumFunctional2D<
//    T, Descriptor>::CopyAndSelectiveFilterNonEquilibriumFunctional2D(T sigma_, bool filterAll) :
//    sigma(sigma_)
//{
//    minIndexFilter = filterAll ? 0 : 1 + Descriptor<T>::d;
//    c = Array<int, 3>(-1, 0, 1);
//    d = Array<T, 3>(-0.25, 0.5, 0.25);
//}
//
// template <typename T, template <typename U> class Descriptor>
// void CopyAndSelectiveFilterNonEquilibriumFunctional3D<T, Descriptor>::process(
//    Box3D domain, NTensorField3D<T> &cTensor, NTensorField3D<T> &fTensor)
//{
//    using namespace descriptors;
//    PLB_PRECONDITION(cTensor.getNdim() == fTensor.getNdim());
//
//    plint nDim = cTensor.getNdim();
//
//    Dot3D coarsePos = cTensor.getLocation();
//    Dot3D finePos = fTensor.getLocation();
//
//    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
//        plint fX = 2 * (iX + coarsePos.x) - finePos.x;
//        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
//            plint fY = 2 * (iY + coarsePos.y) - finePos.y;
//            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
//                plint fZ = 2 * (iZ + coarsePos.z) - finePos.z;
//
//                for (plint iA = 0; iA < minIndexFilter; ++iA) {
//                    cTensor.get(iX, iY, iZ)[iA] =
//                        fTensor.get(fX, fY, fZ)[iA];  // rho and u may not be filtered (only
//                        copied)
//                }
//
//                for (plint iA = minIndexFilter;
//                     iA < nDim - Descriptor<T>::ExternalField::numScalars; ++iA) {
//                    T fl = T();
//                    for (plint iPop = 0; iPop < 3; ++iPop) {
//                        fl += fTensor.get(fX + c[iPop], fY, fZ)[iA] * d[iPop];
//                        fl += fTensor.get(fX, fY + c[iPop], fZ)[iA] * d[iPop];
//                        fl += fTensor.get(fX, fY, fZ + c[iPop])[iA] * d[iPop];
//                    }
//                    cTensor.get(iX, iY, iZ)[iA] = fTensor.get(fX, fY, fZ)[iA] - sigma * fl;
//                }
//
//                for (plint iA = nDim - Descriptor<T>::ExternalField::numScalars; iA < nDim; ++iA)
//                {
//                    cTensor.get(iX, iY, iZ)[iA] =
//                        fTensor.get(fX, fY, fZ)[iA];  // rho and u may not be filtered (only
//                        copied)
//                }
//            }
//        }
//    }
//}
//
// template <typename T, template <typename U> class Descriptor>
// CopyAndSelectiveFilterNonEquilibriumFunctional3D<T, Descriptor>
//    *CopyAndSelectiveFilterNonEquilibriumFunctional3D<T, Descriptor>::clone() const
//{
//    return new CopyAndSelectiveFilterNonEquilibriumFunctional3D<T, Descriptor>(*this);
//}
//
// template <typename T, template <typename U> class Descriptor>
// void CopyAndSelectiveFilterNonEquilibriumFunctional3D<T, Descriptor>::getTypeOfModification(
//    std::vector<modif::ModifT> &modified) const
//{
//    modified[0] = modif::staticVariables;
//    modified[1] = modif::nothing;
//}

// ============== CopyFunctional2D ============== //

template <typename T, template <typename U> class Descriptor>
void CopyFunctional2D<T, Descriptor>::process(
    Box2D domain, NTensorField2D<T> &cTensor, NTensorField2D<T> &fTensor)
{
    global::timer("gr_only_copy").start();

    using namespace descriptors;
    PLB_PRECONDITION(cTensor.getNdim() == fTensor.getNdim())

    plint nDim = cTensor.getNdim();

    Dot2D coarsePos = cTensor.getLocation();
    Dot2D finePos = fTensor.getLocation();

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint fX = 2 * (iX + coarsePos.x) - finePos.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint fY = 2 * (iY + coarsePos.y) - finePos.y;
            for (plint iA = 0; iA < nDim; ++iA) {
                cTensor.get(iX, iY)[iA] = fTensor.get(fX, fY)[iA];
            }
        }
    }
    global::timer("gr_only_copy").stop();
}

template <typename T, template <typename U> class Descriptor>
CopyFunctional2D<T, Descriptor> *CopyFunctional2D<T, Descriptor>::clone() const
{
    return new CopyFunctional2D<T, Descriptor>(*this);
}

template <typename T, template <typename U> class Descriptor>
void CopyFunctional2D<T, Descriptor>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::staticVariables;
    modified[1] = modif::nothing;
}

// ============== DecomposeAndRescaleFunctional2D ============== //

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
DecomposeAndRescaleFunctional2D<T, Descriptor, Engine>::DecomposeAndRescaleFunctional2D(
    T xDt_, T xDxInv_, plint order_) :
    xDt(xDt_), xDxInv(xDxInv_), order(order_)
{ }

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void DecomposeAndRescaleFunctional2D<T, Descriptor, Engine>::process(
    Box2D domain, BlockLattice2D<T, Descriptor> &lattice, NTensorField2D<T> &tensor)
{
    global::timer("gr_only_decomp").start();
    Engine<T, Descriptor> engine;

    std::vector<T> decompAndRescaled;
    Dot2D offset = computeRelativeDisplacement(lattice, tensor);
    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint oX = iX + offset.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint oY = iY + offset.y;

            Cell<T, Descriptor> const &cell = lattice.get(iX, iY);

            // these two last line may need to be changed. Mayb by a global change
            // in the dynamics class in order to return all the relevant relaxation times
            // etc...

            engine.decomposeAndRescale(cell, xDt, order, decompAndRescaled);

            // if ((plint)decompAndRescaled.size() != (plint)tensor.getNdim()) {
            //     pcout << "decomp = " << decompAndRescaled.size() << ", tensir = " <<
            //     tensor.getNdim() << std::endl;
            // }
            PLB_ASSERT(decompAndRescaled.size() == (pluint)tensor.getNdim())

            // std::copy(decompAndRescaled.begin(), decompAndRescaled.end(),
            // tensor.get(oX,oY,oZ));

            for (pluint iA = 0; iA < decompAndRescaled.size(); ++iA) {
                tensor.get(oX, oY)[iA] = decompAndRescaled[iA];
            }
        }
    }
    global::timer("gr_only_decomp").stop();
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
DecomposeAndRescaleFunctional2D<T, Descriptor, Engine>
    *DecomposeAndRescaleFunctional2D<T, Descriptor, Engine>::clone() const
{
    return new DecomposeAndRescaleFunctional2D<T, Descriptor, Engine>(*this);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void DecomposeAndRescaleFunctional2D<T, Descriptor, Engine>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
BlockDomain::DomainT DecomposeAndRescaleFunctional2D<T, Descriptor, Engine>::appliesTo() const
{
    return BlockDomain::bulk;
}

// =================== RecomposeFunctional2D ==================== //

template <typename T, template <typename U> class Descriptor>
RecomposeFunctional2D<T, Descriptor>::RecomposeFunctional2D(plint order_) : order(order_)
{ }

template <typename T, template <typename U> class Descriptor>
void RecomposeFunctional2D<T, Descriptor>::process(
    Box2D domain, BlockLattice2D<T, Descriptor> &lattice, NTensorField2D<T> &tensor)
{
    global::timer("gr_only_recomp").start();
    PLB_ASSERT(domain.x0 == domain.x1 || domain.y0 == domain.y1)
    plint nDim = tensor.getNdim();

    std::vector<T> decomposed(nDim);
    Dot2D offset = computeRelativeDisplacement(lattice, tensor);
    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        plint oX = iX + offset.x;
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            plint oY = iY + offset.y;
            Cell<T, Descriptor> &cell = lattice.get(iX, iY);

            for (plint iA = 0; iA < nDim; ++iA) {
                decomposed[iA] = tensor.get(oX, oY)[iA];
            }

            cell.getDynamics().recompose(cell, decomposed, order);
        }
    }
    global::timer("gr_only_recomp").stop();
}

template <typename T, template <typename U> class Descriptor>
RecomposeFunctional2D<T, Descriptor> *RecomposeFunctional2D<T, Descriptor>::clone() const
{
    return new RecomposeFunctional2D<T, Descriptor>(*this);
}

template <typename T, template <typename U> class Descriptor>
void RecomposeFunctional2D<T, Descriptor>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::staticVariables;
    modified[1] = modif::nothing;
}

template <typename T, template <typename U> class Descriptor>
BlockDomain::DomainT RecomposeFunctional2D<T, Descriptor>::appliesTo() const
{
    return BlockDomain::bulkAndEnvelope;
}

}  // namespace plb

#endif  // GRID_REFINEMENT_FUNCTIONAL_2D_HH
