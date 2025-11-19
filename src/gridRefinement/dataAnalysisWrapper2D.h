/* This file is part of the Palabos library.
 *
 * The Palabos softare is developed since 2011 by FlowKit-Numeca Group Sarl
 * (Switzerland) and the University of Geneva (Switzerland), which jointly
 * own the IP rights for most of the code base. Since October 2019, the
 * Palabos project is maintained by the University of Geneva and accepts
 * source code contributions from the community.
 *
 * Contact:
 * Jonas Latt
 * Computer Science Department
 * University of Geneva
 * 7 Route de Drize
 * 1227 Carouge, Switzerland
 * jonas.latt@unige.ch
 *
 * The most recent release of Palabos can be downloaded at
 * <https://palabos.unige.ch/>
 *
 * The library Palabos is free software: you can redistribute it and/or
 * modify it under the terms of the GNU Affero General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * The library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/** \file
 * Coupling between grids of different refinement level -- header file.
 */

#ifndef ML_DATA_ANALYSIS_WRAPPERS_2D_H
#define ML_DATA_ANALYSIS_WRAPPERS_2D_H

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/couplingActionsGenerator2D.h"
#include "gridRefinement/couplingInterfaceGenerator2D.h"
#include "gridRefinement/multiLevelScalarField2D.h"
#include "gridRefinement/multiLevelTensorField2D.h"

namespace plb {

/* ******************************************************************* */
/* *************** PART I. Multi-block wrappers: Block-Lattice ****** */
/* ******************************************************************* */

/* *************** Density ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeDensity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, MultiLevelScalarField2D<T> &densities,
    Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarField2D<T> > computeDensity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > computeDensity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop);

/* *************** Velocity ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeVelocity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T, Descriptor<T>::d> &velocities, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorField2D<T, Descriptor<T>::d> > computeVelocity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d> > computeVelocity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop);

/* *************** Density ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, MultiLevelScalarField2D<T> &densities,
    Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarField2D<T> > computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T> &densities, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop);

/* *************** Velocity ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T, Descriptor<T>::d> &velocities, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorField2D<T, Descriptor<T>::d> > computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d> &velocities, Box2D domain,
    plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d> > computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop);

template <typename T>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, 3> > computeVelocity(
    MultiLevelTensorField2D<T, 3> &velocities, Box2D domain, plint levelOfDomain, bool crop);

template <typename T>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, 3> > computeVelocity(
    MultiLevelTensorField2D<T, 3> &velocities, Box2D domain, plint levelOfDomain, bool crop);

/* *************** Kinematic Eddy Viscosity ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarField2D<T> &eddyViscosities, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarField2D<T> > computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T> &eddyViscosities, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop);

/* *************** Strain Rate ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeStrainRateFromStress(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T, SymmetricTensor<T, Descriptor>::n> &strainRates, Box2D domain,
    plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorField2D<T, SymmetricTensor<T, Descriptor>::n> >
    computeStrainRateFromStress(
        MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeStrainRateFromStress(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T, SymmetricTensor<T, Descriptor>::n> &strainRates,
    Box2D domain, plint levelOfDomain);

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, SymmetricTensor<T, Descriptor>::n> >
    computeStrainRateFromStress(
        MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
        bool crop);

/* ******************************************************************* */
/* *************** PART II. Multi-block wrappers: Scalar-Field ******** */
/* ******************************************************************* */

/* *************** copy ****************************************** */

template <typename T>
void copy(
    MultiLevelScalarField2D<T> &from, const Box2D &fromDomain, plint levelOfFromDomain,
    MultiLevelScalarFieldForOutput2D<T> &to, const Box2D &toDomain, plint levelOfToDomain);

template <typename T>
void copy(
    MultiLevelScalarField2D<T> &from, MultiLevelScalarFieldForOutput2D<T> &to, const Box2D &domain,
    plint levelOfDomain);

/* *************** exportForOutput ****************************************** */

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > exportForOutput(
    MultiLevelScalarField2D<T> &from, const Box2D &fromDomain, plint levelOfFromDomain, bool crop);

/* *************** Extract Sub-MultiLevelScalarField *************************** */

template <typename T>
void extractSubDomain(
    MultiLevelScalarField2D<T> &field, MultiLevelScalarField2D<T> &extractedField,
    const Box2D &domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > extractSubDomain(
    MultiLevelScalarField2D<T> &field, const Box2D &domain, plint levelOfDomain);

/* *************** add ****************************************** */

template <typename T>
void add(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aPlusB, const Box2D &domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > add(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** addInPlace ****************************************** */

template <typename T>
void addInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** subtract ****************************************** */

template <typename T>
void subtract(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aMinusB, const Box2D &domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > subtract(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** subtractInPlace ****************************************** */

template <typename T>
void subtractInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** multiply ****************************************** */

template <typename T>
void multiply(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aMinusB, const Box2D &domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > multiply(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** multiplyInPlace ****************************************** */

template <typename T>
void multiplyInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** multiply by scalar ****************************************** */

template <typename T>
void multiply(
    MultiLevelScalarField2D<T> &A, T alpha, MultiLevelScalarField2D<T> &aTimesB,
    const Box2D &domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > multiply(
    MultiLevelScalarField2D<T> &A, T alpha, const Box2D &domain, plint levelOfDomain);

/* *************** multiplyInPlace by scalar ****************************************** */

template <typename T>
void multiplyInPlace(
    MultiLevelScalarField2D<T> &A, T alpha, const Box2D &domain, plint levelOfDomain);

/* *************** divide ****************************************** */

template <typename T>
void divide(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aMinusB, const Box2D &domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > divide(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** divideInPlace ****************************************** */

template <typename T>
void divideInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain);

/* ******************************************************************* */
/* *************** PART III. Multi-block wrappers: Tensor-field ******* */
/* ******************************************************************* */

/* *************** copy ****************************************** */

template <typename T, int nDim>
void copy(
    MultiLevelTensorField2D<T, nDim> &from, const Box2D &fromDomain, plint levelOfFromDomain,
    MultiLevelTensorFieldForOutput2D<T, nDim> &to, const Box2D &toDomain, plint levelOfToDomain);

template <typename T, int nDim>
void copy(
    MultiLevelTensorField2D<T, nDim> &from, MultiLevelTensorFieldForOutput2D<T, nDim> &to,
    const Box2D &domain, plint levelOfDomain);

/* *************** exportForOutput ****************************************** */

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim> > exportForOutput(
    MultiLevelTensorField2D<T, nDim> &from, const Box2D &fromDomain, plint levelOfFromDomain,
    bool crop);

/* *************** Extract Sub-TensorField *************************** */

template <typename T, int nDim>
void extractSubDomain(
    MultiLevelTensorField2D<T, nDim> &field, MultiLevelTensorField2D<T, nDim> &extractedField,
    const Box2D &domain, plint levelOfDomain);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > extractSubDomain(
    MultiLevelTensorField2D<T, nDim> &field, const Box2D &domain, plint levelOfDomain);

/* ***** Component (multilevel scalar-field) out of a multilevel-tensor-field *** */

template <typename T, int nDim>
void extractComponent(
    MultiLevelTensorField2D<T, nDim> &tensorField, MultiLevelScalarField2D<T> &component,
    const Box2D &domain, plint levelOfDomain, int iComponent);

template <typename T, int nDim>
std::unique_ptr<MultiLevelScalarField2D<T> > extractComponent(
    MultiLevelTensorField2D<T, nDim> &tensorField, const Box2D &domain, plint levelOfDomain,
    int iComponent);

/* *************** add ****************************************** */

template <typename T, int nDim>
void add(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aPlusB, const Box2D &domain, plint levelOfDomain);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > add(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** addInPlace ****************************************** */

template <typename T, int nDim>
void addInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** subtract ****************************************** */

template <typename T, int nDim>
void subtract(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aMinusB, const Box2D &domain, plint levelOfDomain);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > subtract(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** subtractInPlace ****************************************** */

template <typename T, int nDim>
void subtractInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** multiply ****************************************** */

template <typename T, int nDim>
void multiply(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aMinusB, const Box2D &domain, plint levelOfDomain);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > multiply(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** multiplyInPlace ****************************************** */

template <typename T, int nDim>
void multiplyInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** multiply by scalar ****************************************** */

template <typename T, int nDim>
void multiply(
    MultiLevelTensorField2D<T, nDim> &A, T alpha, MultiLevelTensorField2D<T, nDim> &aTimesB,
    const Box2D &domain, plint levelOfDomain);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > multiply(
    MultiLevelTensorField2D<T, nDim> &A, T alpha, const Box2D &domain, plint levelOfDomain);

/* *************** multiplyInPlace by scalar ****************************************** */

template <typename T, int nDim>
void multiplyInPlace(
    MultiLevelTensorField2D<T, nDim> &A, T alpha, const Box2D &domain, plint levelOfDomain);

/* *************** divide ****************************************** */

template <typename T, int nDim>
void divide(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aMinusB, const Box2D &domain, plint levelOfDomain);

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > divide(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** divideInPlace ****************************************** */

template <typename T, int nDim>
void divideInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain);

/* *************** Vorticity ****************************************** */

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > computeVorticity(
    const MultiLevelTensorField2D<T, 2> &velocities, Box2D domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > computeVorticity(
    const MultiLevelTensorFieldForOutput2D<T, 2> &velocities, Box2D domain, plint levelOfDomain,
    bool crop);

/* *************** Strain Rate from Velocity field ********************* */

template <typename T>
std::unique_ptr<MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n> > computeStrainRate(
    const MultiLevelTensorField2D<T, 2> &velocities, Box2D domain, plint levelOfDomain);


/* *************** Q-criterion from vorticity and strain rate fields ******************** */

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > computeQcriterion(
    const MultiLevelScalarField2D<T> &vorticity, const MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n> &S,
    Box2D domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > computeQcriterion(
    const MultiLevelScalarField2D<T> &vorticity, const MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n> &S,
    Box2D domain, plint levelOfDomain, bool crop);

/* *************** lambda2-criterion from vorticity and strain rate fields ******************** */
#ifndef PLB_BGP
#ifdef PLB_USE_EIGEN

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > computeLambda2(
    const MultiLevelTensorField2D<T, 3> &vorticity, const MultiLevelTensorField2D<T, 6> &S,
    Box2D domain, plint levelOfDomain);

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > computeLambda2(
    const MultiLevelTensorField2D<T, 3> &vorticity, const MultiLevelTensorField2D<T, 6> &S,
    Box2D domain, plint levelOfDomain, bool crop);

#endif
#endif

}  // namespace plb

#endif  // ML_DATA_ANALYSIS_WRAPPERS_2D_H
