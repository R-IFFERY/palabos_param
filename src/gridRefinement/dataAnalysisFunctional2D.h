//
// Created by wk on 2022/11/23.
//

#ifndef ML_DATA_ANALYSIS_FUNCTIONAL_2D_H
#define ML_DATA_ANALYSIS_FUNCTIONAL_2D_H

#include "atomicBlock/dataProcessingFunctional2D.h"
#include "atomicBlock/reductiveDataProcessingFunctional2D.h"
#include "core/globalDefs.h"
#include "latticeBoltzmann/geometricOperationTemplates.h"

namespace plb {

/* *************** PART I ******************************************** */
/* *************** Analysis of the block-lattice ********************* */
/* ******************************************************************* */

/* *************** Data Functionals for BlockLattice ***************** */

template <typename T, template <typename U> class Descriptor>
class BulkAndEnvelopeDensityFunctional2D : public BoxProcessingFunctional2D_LS<T, Descriptor, T> {
public:
    virtual void process(
        Box2D domain, BlockLattice2D<T, Descriptor> &lattice, ScalarField2D<T> &scalarField);
    virtual BulkAndEnvelopeDensityFunctional2D<T, Descriptor> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;
};

template <typename T, template <typename U> class Descriptor>
class BulkAndEnvelopeVelocityFunctional2D :
    public BoxProcessingFunctional2D_LT<T, Descriptor, T, Descriptor<T>::d> {
public:
    virtual void process(
        Box2D domain, BlockLattice2D<T, Descriptor> &lattice,
        TensorField2D<T, Descriptor<T>::d> &tensorField);
    virtual BulkAndEnvelopeVelocityFunctional2D<T, Descriptor> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;
};

/* *************** PART II ******************************************* */
/* *************** Analysis of the scalar-field ********************** */
/* ******************************************************************* */

/* *************** Data Functionals for scalar-fields **************** */

template <typename T1, typename T2>
class CopyBulkAndEnvelopeScalarFunctional2D : public BoxProcessingFunctional2D_SS<T1, T2> {
public:
    virtual void process(Box2D domain, ScalarField2D<T1> &field1, ScalarField2D<T2> &field2);
    virtual CopyBulkAndEnvelopeScalarFunctional2D<T1, T2> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;
};

/* *************** PART III ****************************************** */
/* *************** Analysis of the tensor-field ********************** */
/* ******************************************************************* */

template <typename T1, typename T2, int nDim>
class CopyBulkAndEnvelopeTensorFunctional2D :
    public BoxProcessingFunctional2D_TT<T1, nDim, T2, nDim> {
public:
    virtual void process(
        Box2D domain, TensorField2D<T1, nDim> &field1, TensorField2D<T2, nDim> &field2);
    virtual CopyBulkAndEnvelopeTensorFunctional2D<T1, T2, nDim> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;
};

template <typename T, int nDim>
class BulkVorticityFunctional2D : public BoxProcessingFunctional2D_ST<T, T, nDim> {
public:
    virtual void process(
        Box2D domain, ScalarField2D<T> &vorticity, TensorField2D<T, nDim> &velocity);
    virtual BulkVorticityFunctional2D<T, nDim> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;
};

template <typename T, int nDim>
class BulkStrainRateFunctional2D :
    public BoxProcessingFunctional2D_TT<T, nDim, T, SymmetricTensorImpl<T, nDim>::n> {
public:
    virtual void process(
        Box2D domain, TensorField2D<T, nDim> &velocity,
        TensorField2D<T, SymmetricTensorImpl<T, nDim>::n> &S);
    virtual BulkStrainRateFunctional2D<T, nDim> *clone() const;
    virtual void getTypeOfModification(std::vector<modif::ModifT> &modified) const;
    virtual BlockDomain::DomainT appliesTo() const;
};

}  // namespace plb

#endif  // ML_DATA_ANALYSIS_FUNCTIONAL_2D_H
