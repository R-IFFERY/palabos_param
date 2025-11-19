//
// Created by wk on 2022/11/23.
//

#ifndef ML_DATA_ANALYSIS_FUNCTIONAL_2D_HH
#define ML_DATA_ANALYSIS_FUNCTIONAL_2D_HH

#include <cmath>
#include <limits>

#include "atomicBlock/atomicBlock2D.h"
#include "atomicBlock/blockLattice2D.h"
#include "atomicBlock/dataField2D.h"
#include "core/blockStatistics.h"
#include "core/globalDefs.h"
#include "core/plbDebug.h"
#include "core/util.h"
#include "gridRefinement/dataAnalysisFunctional2D.h"
#include "finiteDifference/fdStencils1D.h"
#include "latticeBoltzmann/geometricOperationTemplates.h"
#include "latticeBoltzmann/momentTemplates.h"

namespace plb {

/* *************** PART I ******************************************** */
/* *************** Analysis of the block-lattice ********************* */
/* ******************************************************************* */

/* *************** Data Functionals for BlockLattice ***************** */
template <typename T, template <typename U> class Descriptor>
void BulkAndEnvelopeDensityFunctional2D<T, Descriptor>::process(
    Box2D domain, BlockLattice2D<T, Descriptor> &lattice, ScalarField2D<T> &scalarField)
{
    Dot2D offset = computeRelativeDisplacement(lattice, scalarField);
    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            scalarField.get(iX + offset.x, iY + offset.y) = lattice.get(iX, iY).computeDensity();
        }
    }
}

template <typename T, template <typename U> class Descriptor>
BulkAndEnvelopeDensityFunctional2D<T, Descriptor>
    *BulkAndEnvelopeDensityFunctional2D<T, Descriptor>::clone() const
{
    return new BulkAndEnvelopeDensityFunctional2D<T, Descriptor>(*this);
}

template <typename T, template <typename U> class Descriptor>
void BulkAndEnvelopeDensityFunctional2D<T, Descriptor>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

template <typename T, template <typename U> class Descriptor>
BlockDomain::DomainT BulkAndEnvelopeDensityFunctional2D<T, Descriptor>::appliesTo() const
{
    return BlockDomain::bulkAndEnvelope;
}

template <typename T, template <typename U> class Descriptor>
void BulkAndEnvelopeVelocityFunctional2D<T, Descriptor>::process(
    Box2D domain, BlockLattice2D<T, Descriptor> &lattice,
    TensorField2D<T, Descriptor<T>::d> &tensorField)
{
    Dot2D offset = computeRelativeDisplacement(lattice, tensorField);
    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            lattice.get(iX, iY).computeVelocity(tensorField.get(iX + offset.x, iY + offset.y));
        }
    }
}

template <typename T, template <typename U> class Descriptor>
BulkAndEnvelopeVelocityFunctional2D<T, Descriptor>
    *BulkAndEnvelopeVelocityFunctional2D<T, Descriptor>::clone() const
{
    return new BulkAndEnvelopeVelocityFunctional2D<T, Descriptor>(*this);
}

template <typename T, template <typename U> class Descriptor>
void BulkAndEnvelopeVelocityFunctional2D<T, Descriptor>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

template <typename T, template <typename U> class Descriptor>
BlockDomain::DomainT BulkAndEnvelopeVelocityFunctional2D<T, Descriptor>::appliesTo() const
{
    return BlockDomain::bulkAndEnvelope;
}

/* *************** PART II ******************************************* */
/* *************** Analysis of the scalar-field ********************** */
/* ******************************************************************* */

/* *************** Data Functionals for scalar-fields **************** */

template <typename T1, typename T2>
void CopyBulkAndEnvelopeScalarFunctional2D<T1, T2>::process(
    Box2D domain, ScalarField2D<T1> &field1, ScalarField2D<T2> &field2)
{
    Dot2D offset = computeRelativeDisplacement(field1, field2);

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            field2.get(iX + offset.x, iY + offset.y) = (T2)field1.get(iX, iY);
        }
    }
}

template <typename T1, typename T2>
CopyBulkAndEnvelopeScalarFunctional2D<T1, T2>
    *CopyBulkAndEnvelopeScalarFunctional2D<T1, T2>::clone() const
{
    return new CopyBulkAndEnvelopeScalarFunctional2D<T1, T2>(*this);
}

template <typename T1, typename T2>
void CopyBulkAndEnvelopeScalarFunctional2D<T1, T2>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

template <typename T1, typename T2>
BlockDomain::DomainT CopyBulkAndEnvelopeScalarFunctional2D<T1, T2>::appliesTo() const
{
    return BlockDomain::bulkAndEnvelope;
}

/* *************** PART III ****************************************** */
/* *************** Analysis of the tensor-field ********************** */
/* ******************************************************************* */

template <typename T1, typename T2, int nDim>
void CopyBulkAndEnvelopeTensorFunctional2D<T1, T2, nDim>::process(
    Box2D domain, TensorField2D<T1, nDim> &field1, TensorField2D<T2, nDim> &field2)
{
    Dot2D offset = computeRelativeDisplacement(field1, field2);

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (int iDim = 0; iDim < nDim; ++iDim) {
                field2.get(iX + offset.x, iY + offset.y)[iDim] = (T2)field1.get(iX, iY)[iDim];
            }
        }
    }
}

template <typename T1, typename T2, int nDim>
CopyBulkAndEnvelopeTensorFunctional2D<T1, T2, nDim>
    *CopyBulkAndEnvelopeTensorFunctional2D<T1, T2, nDim>::clone() const
{
    return new CopyBulkAndEnvelopeTensorFunctional2D<T1, T2, nDim>(*this);
}

template <typename T1, typename T2, int nDim>
void CopyBulkAndEnvelopeTensorFunctional2D<T1, T2, nDim>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

template <typename T1, typename T2, int nDim>
BlockDomain::DomainT CopyBulkAndEnvelopeTensorFunctional2D<T1, T2, nDim>::appliesTo() const
{
    return BlockDomain::bulkAndEnvelope;
}

template <typename T, int nDim>
void BulkVorticityFunctional2D<T, nDim>::process(
    Box2D domain, ScalarField2D<T> &vorticity, TensorField2D<T, nDim> &velocity)
{
    Dot2D offset = computeRelativeDisplacement(vorticity, velocity);
    // bulk
    for (plint iX = domain.x0 + 1; iX <= domain.x1 - 1; ++iX) {
        for (plint iY = domain.y0 + 1; iY <= domain.y1 - 1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::bulkVorticity(velocity, iX2, iY2);
        }
    }
    //-x Edge
    for (plint iX = domain.x0; iX <= domain.x0; ++iX) {
        for (plint iY = domain.y0 + 1; iY <= domain.y1 - 1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::edgeVorticity(velocity, 0, -1, iX2, iY2);
        }
    }
    //+x Edge
    for (plint iX = domain.x1; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0 + 1; iY <= domain.y1 - 1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::edgeVorticity(velocity, 0, 1, iX2, iY2);
        }
    }
    //-y Edge
    for (plint iX = domain.x0 + 1; iX <= domain.x1 - 1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y0; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::edgeVorticity(velocity, 1, -1, iX2, iY2);
        }
    }
    //+y Edge
    for (plint iX = domain.x0 + 1; iX <= domain.x1 - 1; ++iX) {
        for (plint iY = domain.y1; iY <= domain.y1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::edgeVorticity(velocity, 1, 1, iX2, iY2);
        }
    }
    //-- Corner
    for (plint iX = domain.x0; iX <= domain.x0; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y0; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::cornerVorticity(velocity, -1, -1, iX2, iY2);
        }
    }
    //-+ Corner
    for (plint iX = domain.x0; iX <= domain.x0; ++iX) {
        for (plint iY = domain.y1; iY <= domain.y1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::cornerVorticity(velocity, -1, 1, iX2, iY2);
        }
    }
    //+- Corner
    for (plint iX = domain.x1; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y0; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::cornerVorticity(velocity, 1, -1, iX2, iY2);
        }
    }
    //++ Corner
    for (plint iX = domain.x1; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y1; iY <= domain.y1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            vorticity.get(iX, iY) = fdDataField::cornerVorticity(velocity, 1, 1, iX2, iY2);
        }
    }
}

template <typename T, int nDim>
BulkVorticityFunctional2D<T, nDim>
    *BulkVorticityFunctional2D<T, nDim>::clone() const
{
    return new BulkVorticityFunctional2D<T, nDim>(*this);
}

template <typename T, int nDim>
void BulkVorticityFunctional2D<T, nDim>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::staticVariables;
    modified[1] = modif::nothing;
}

template <typename T, int nDim>
BlockDomain::DomainT BulkVorticityFunctional2D<T, nDim>::appliesTo() const
{
    return BlockDomain::bulk;
}

template <typename T, int nDim>
void BulkStrainRateFunctional2D<T, nDim>::process(
    Box2D domain, TensorField2D<T, nDim> &velocity,
    TensorField2D<T, SymmetricTensorImpl<T, nDim>::n> &S)
{
    typedef SymmetricTensorImpl<T, nDim> tensor;
    Dot2D offset = computeRelativeDisplacement(velocity, S);
    // bulk
    for (plint iX = domain.x0 + 1; iX <= domain.x1 - 1; ++iX) {
        for (plint iY = domain.y0 + 1; iY <= domain.y1 - 1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::bulkXderiv(velocity, iX, iY, 0);
            el[tensor::yy] = fdDataField::bulkYderiv(velocity, iX, iY, 1);
            el[tensor::xy] = (fdDataField::bulkXderiv(velocity, iX, iY, 1)
                              + fdDataField::bulkYderiv(velocity, iX, iY, 0))
                             / (T)2;
        }
    }
    //-x Edge
    for (plint iX = domain.x0; iX <= domain.x0; ++iX) {
        for (plint iY = domain.y0 + 1; iY <= domain.y1 - 1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::edgeXderiv(velocity, 0, -1, iX, iY, 0);
            el[tensor::yy] = fdDataField::edgeYderiv(velocity, 0, -1, iX, iY, 1);
            el[tensor::xy] =
                (fdDataField::edgeXderiv(velocity, 0, -1, iX, iY, 1)
                 + fdDataField::edgeYderiv(velocity, 0, -1, iX, iY, 0))
                / (T)2;
        }
    }
    //+x Edge
    for (plint iX = domain.x1; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0 + 1; iY <= domain.y1 - 1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::edgeXderiv(velocity, 0, 1, iX, iY, 0);
            el[tensor::yy] = fdDataField::edgeYderiv(velocity, 0, 1, iX, iY, 1);
            el[tensor::xy] =
                (fdDataField::edgeXderiv(velocity, 0, 1, iX, iY, 1)
                 + fdDataField::edgeYderiv(velocity, 0, 1, iX, iY, 0))
                / (T)2;
        }
    }
    //-y Edge
    for (plint iX = domain.x0 + 1; iX <= domain.x1 - 1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y0; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::edgeXderiv(velocity, 1, -1, iX, iY, 0);
            el[tensor::yy] = fdDataField::edgeYderiv(velocity, 1, -1, iX, iY, 1);
            el[tensor::xy] =
                (fdDataField::edgeXderiv(velocity, 1, -1, iX, iY, 1)
                 + fdDataField::edgeYderiv(velocity, 1, -1, iX, iY, 0))
                / (T)2;
        }
    }
    //+y Edge
    for (plint iX = domain.x0 + 1; iX <= domain.x1 - 1; ++iX) {
        for (plint iY = domain.y1; iY <= domain.y1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::edgeXderiv(velocity, 1, 1, iX, iY, 0);
            el[tensor::yy] = fdDataField::edgeYderiv(velocity, 1, 1, iX, iY, 1);
            el[tensor::xy] =
                (fdDataField::edgeXderiv(velocity, 1, 1, iX, iY, 1)
                 + fdDataField::edgeYderiv(velocity, 1, 1, iX, iY, 0))
                / (T)2;
        }
    }
    //-- Corner
    for (plint iX = domain.x0; iX <= domain.x0; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y0; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::cornerXderiv(velocity, -1, -1, iX, iY, 0);
            el[tensor::yy] = fdDataField::cornerYderiv(velocity, -1, -1, iX, iY, 1);
            el[tensor::xy] = (fdDataField::cornerXderiv(velocity, -1, -1, iX, iY, 1)
                              + fdDataField::cornerYderiv(velocity, -1, -1, iX, iY, 0))
                             / (T)2;
        }
    }
    //-+ Corner
    for (plint iX = domain.x0; iX <= domain.x0; ++iX) {
        for (plint iY = domain.y1; iY <= domain.y1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::cornerXderiv(velocity, -1, 1, iX, iY, 0);
            el[tensor::yy] = fdDataField::cornerYderiv(velocity, -1, 1, iX, iY, 1);
            el[tensor::xy] = (fdDataField::cornerXderiv(velocity, -1, 1, iX, iY, 1)
                              + fdDataField::cornerYderiv(velocity, -1, 1, iX, iY, 0))
                             / (T)2;
        }
    }
    //+- Corner
    for (plint iX = domain.x1; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y0; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::cornerXderiv(velocity, 1, -1, iX, iY, 0);
            el[tensor::yy] = fdDataField::cornerYderiv(velocity, 1, -1, iX, iY, 1);
            el[tensor::xy] = (fdDataField::cornerXderiv(velocity, 1, -1, iX, iY, 1)
                              + fdDataField::cornerYderiv(velocity, 1, -1, iX, iY, 0))
                             / (T)2;
        }
    }
    //++ Corner
    for (plint iX = domain.x1; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y1; iY <= domain.y1; ++iY) {
            plint iX2 = iX + offset.x;
            plint iY2 = iY + offset.y;
            Array<T, SymmetricTensorImpl<T, nDim>::n> &el = S.get(iX2, iY2);
            el[tensor::xx] = fdDataField::cornerXderiv(velocity, 1, 1, iX, iY, 0);
            el[tensor::yy] = fdDataField::cornerYderiv(velocity, 1, 1, iX, iY, 1);
            el[tensor::xy] = (fdDataField::cornerXderiv(velocity, 1, 1, iX, iY, 1)
                              + fdDataField::cornerYderiv(velocity, 1, 1, iX, iY, 0))
                             / (T)2;
        }
    }
}

template <typename T, int nDim>
BulkStrainRateFunctional2D<T, nDim> *BulkStrainRateFunctional2D<T, nDim>::clone() const
{
    return new BulkStrainRateFunctional2D<T, nDim>(*this);
}

template <typename T, int nDim>
void BulkStrainRateFunctional2D<T, nDim>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::nothing;
    modified[1] = modif::staticVariables;
}

template <typename T, int nDim>
BlockDomain::DomainT BulkStrainRateFunctional2D<T, nDim>::appliesTo() const
{
    return BlockDomain::bulk;
}
}  // namespace plb

#endif  // ML_DATA_ANALYSIS_FUNCTIONAL_2D_HH
