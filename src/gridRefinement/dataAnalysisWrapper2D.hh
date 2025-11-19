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
 * Helper functions for data analysis -- header file.
 */

#ifndef ML_DATA_ANALYSIS_WRAPPER_2D_HH
#define ML_DATA_ANALYSIS_WRAPPER_2D_HH

#include "dataProcessors/dataAnalysisFunctional2D.h"
#include "gridRefinement/dataAnalysisWrapper2D.h"
#include "gridRefinement/multiLevelFieldGenerator2D.h"
#include "gridRefinement/multiLevelWrapper2D.h"
#include "gridRefinement/dataAnalysisFunctional2D.h"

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
    Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxDensityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices, densities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarField2D<T>> computeDensity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> densities =
        generateMultiLevelScalarField2D<T>(lattices.getQgs(), domain, levelOfDomain);

    computeDensity(lattices, *densities, domain, levelOfDomain);

    return densities;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> computeDensity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop)
{
    return exportForOutput(
        *computeDensity(lattices, domain, levelOfDomain), domain, levelOfDomain, crop);
}

/* *************** Velocity ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeVelocity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T, Descriptor<T>::d> &velocities, Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxVelocityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices, velocities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorField2D<T, Descriptor<T>::d>> computeVelocity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, Descriptor<T>::d>> velocities =
        generateMultiLevelTensorField2D<T, Descriptor<T>::d>(
            lattices.getQgs(), domain, levelOfDomain);

    computeVelocity(lattices, *velocities, domain, levelOfDomain);

    return velocities;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d>> computeVelocity(
    MultiLevelActions2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop)
{
    return exportForOutput(
        *computeVelocity(lattices, domain, levelOfDomain), domain, levelOfDomain, crop);
}

/* ******************************************************************* */
/* *************** PART I. Multi-block wrappers: Block-Lattice ****** */
/* ******************************************************************* */

/* *************** Density ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, MultiLevelScalarField2D<T> &densities,
    Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxDensityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices, densities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarField2D<T>> computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> densities =
        generateMultiLevelScalarField2D<T>(lattices.getQgs(), domain, levelOfDomain);

    computeDensity(lattices, *densities, domain, levelOfDomain);

    return densities;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T> &densities, Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BulkAndEnvelopeDensityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices, densities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> computeDensity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop)
{
    std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> densities =
        generateMultiLevelScalarFieldForOutput2D<T>(lattices.getQgs(), domain, levelOfDomain, crop);

    computeDensity(lattices, *densities, domain, levelOfDomain);

    return densities;

    // return exportForOutput(*computeDensity(lattices, domain, levelOfDomain), domain,
    // levelOfDomain, crop);
}

/* *************** Velocity ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T, Descriptor<T>::d> &velocities, Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxVelocityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices, velocities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorField2D<T, Descriptor<T>::d>> computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, Descriptor<T>::d>> velocities =
        generateMultiLevelTensorField2D<T, Descriptor<T>::d>(
            lattices.getQgs(), domain, levelOfDomain);

    computeVelocity(lattices, *velocities, domain, levelOfDomain);

    return velocities;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d> &velocities, Box2D domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(
        new BulkAndEnvelopeVelocityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices,
        velocities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d>> computeVelocity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop)
{
    std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d>> velocities =
        generateMultiLevelTensorFieldForOutput2D<T, Descriptor<T>::d>(
            lattices.getQgs(), domain, levelOfDomain, crop);

    computeVelocity(lattices, *velocities, domain, levelOfDomain);

    return velocities;

    // return exportForOutput(*computeVelocity(lattices, domain, levelOfDomain), domain,
    // levelOfDomain, crop);
}

template <typename T>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, 2>> computeVelocity(
    MultiLevelTensorField2D<T, 2> &velocities, Box2D domain, plint levelOfDomain, bool crop)
{
    return exportForOutput(velocities, domain, levelOfDomain, crop);
}

/* *************** Kinematic Eddy Viscosity ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarField2D<T> &eddyViscosities, Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxKinematicEddyViscosityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices,
        eddyViscosities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarField2D<T>> computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> eddyViscosities =
        generateMultiLevelScalarField2D<T>(lattices.getQgs(), domain, levelOfDomain);

    computeKinematicEddyViscosity(lattices, *eddyViscosities, domain, levelOfDomain);

    return eddyViscosities;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelScalarFieldForOutput2D<T> &eddyViscosities, Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxKinematicEddyViscosityFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices,
        eddyViscosities);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> computeKinematicEddyViscosity(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
    bool crop)
{
    std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> eddyViscosities =
        generateMultiLevelScalarFieldForOutput2D<T>(lattices.getQgs(), domain, levelOfDomain, crop);

    computeKinematicEddyViscosity(lattices, *eddyViscosities, domain, levelOfDomain);

    return eddyViscosities;

    // return exportForOutput(*computeKinematicEddyViscosity(lattices, domain, levelOfDomain),
    // domain, levelOfDomain, crop);
}

/* *************** Strain Rate ****************************************** */

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeStrainRateFromStress(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorField2D<T, SymmetricTensor<T, Descriptor>::n> &strainRates, Box2D domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxStrainRateFromStressFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices,
        strainRates);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorField2D<T, SymmetricTensor<T, Descriptor>::n>>
    computeStrainRateFromStress(
        MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, SymmetricTensor<T, Descriptor>::n>> strainRates =
        generateMultiLevelTensorField2D<T, SymmetricTensor<T, Descriptor>::n>(
            lattices.getQgs(), domain, levelOfDomain);

    computeStrainRateFromStress(lattices, *strainRates, domain, levelOfDomain);

    return strainRates;
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
void computeStrainRateFromStress(
    MultiLevelCoupling2D<T, Descriptor, Engine> &lattices,
    MultiLevelTensorFieldForOutput2D<T, SymmetricTensor<T, Descriptor>::n> &strainRates,
    Box2D domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new BoxStrainRateFromStressFunctional2D<T, Descriptor>(), domain, levelOfDomain, lattices,
        strainRates);
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, SymmetricTensor<T, Descriptor>::n>>
    computeStrainRateFromStress(
        MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, Box2D domain, plint levelOfDomain,
        bool crop)
{
    std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, SymmetricTensor<T, Descriptor>::n>>
        strainRates =
            generateMultiLevelTensorFieldForOutput2D<T, SymmetricTensor<T, Descriptor>::n>(
                lattices.getQgs(), domain, levelOfDomain, crop);

    computeStrainRateFromStress(lattices, *strainRates, domain, levelOfDomain);

    return strainRates;

    // return exportForOutput(*computeStrainRateFromStress(lattices, domain, levelOfDomain), domain,
    // levelOfDomain, crop);
}

/* ******************************************************************* */
/* *************** PART II. Multi-block wrappers: Scalar-Field ******** */
/* ******************************************************************* */

/* ========================= copy ============================ */
template <typename T>
void copy(
    MultiLevelScalarField2D<T> &from, const Box2D &fromDomain, plint levelOfFromDomain,
    MultiLevelScalarFieldForOutput2D<T> &to, const Box2D &toDomain, plint levelOfToDomain)
{
    PLB_ASSERT(from.getNumLevels() == to.getNumLevels() && 
        "MultiScalarTensorField3D (from) must have the save number of levels as the MultiLevelScalarFieldForOutput2D (to)")

    for (plint iA = 0; iA < from.getNumLevels(); ++iA) {
        Box2D currentFromDomain =
            (iA - levelOfFromDomain >= 0)
                ? fromDomain.multiply(util::intTwoToThePower(iA - levelOfFromDomain))
                : fromDomain.divide(util::intTwoToThePower(levelOfFromDomain - iA));

        Box2D currentToDomain =
            (iA - levelOfToDomain >= 0)
                ? toDomain.multiply(util::intTwoToThePower(iA - levelOfToDomain))
                : toDomain.divide(util::intTwoToThePower(levelOfToDomain - iA));

        copy(from.getLevel(iA), currentFromDomain, to.getLevel(iA), currentToDomain);
    }
}

/* ========================= copy with same from and to domains ============================ */
template <typename T>
void copy(
    MultiLevelScalarField2D<T> &from, MultiLevelScalarFieldForOutput2D<T> &to, const Box2D &domain,
    plint levelOfDomain)
{
    PLB_ASSERT(from.getNumLevels() == to.getNumLevels() && 
        "MultiScalarTensorField3D (from) must have the save number of levels as the MultiLevelScalarFieldForOutput2D (to)")

    for (plint iA = 0; iA < from.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));

//        applyProcessingFunctional(
//            new CopyBulkAndEnvelopeScalarFunctional2D<T, T>, currentDomain, from.getLevel(iA),
//            to.getLevel(iA));

                copy(from.getLevel(iA), to.getLevel(iA), currentDomain);
    }
}

/* *************** exportForOutput ****************************************** */

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> exportForOutput(
    MultiLevelScalarField2D<T> &from, const Box2D &domain, plint levelOfDomain, bool crop)
{
    std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> output =
        generateMultiLevelScalarFieldForOutput2D<T>(from.getQgs(), domain, levelOfDomain, crop);

    copy(from, *output, domain, levelOfDomain);

    return output;
}

/* *************** Extract Sub-MultiLevelTensorField *************************** */

template <typename T>
void extractSubDomain(
    MultiLevelScalarField2D<T> &field, MultiLevelScalarField2D<T> &extractedField,
    const Box2D &domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new ExtractScalarSubDomainFunctional2D<T>, domain, levelOfDomain, field, extractedField);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> extractSubDomain(
    MultiLevelScalarField2D<T> &field, const Box2D &domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> extractedField =
        generateMultiLevelScalarField2D<T>(field.getQgs(), domain, levelOfDomain);

    extractSubDomain(field, *extractedField, domain, levelOfDomain);

    return extractedField;
}

/* *************** add ****************************************** */

template <typename T>
void add(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aPlusB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelScalarField2D<T> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aPlusB);
    applyProcessingFunctional(new A_plus_B_functional2D<T>, domain, levelOfDomain, fields);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> add(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> aPlusB =
        generateMultiLevelScalarField2D<T>(A.getQgs(), domain, levelOfDomain);

    add(A, B, *aPlusB, domain, levelOfDomain);

    return aPlusB;
}

/* *************** addInPlace ****************************************** */

template <typename T>
void addInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(new A_plus_B_inplace_functional2D<T>, domain, levelOfDomain, A, B);
}

/* *************** subtract ****************************************** */

template <typename T>
void subtract(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aMinusB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelScalarField2D<T> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aMinusB);
    applyProcessingFunctional(new A_minus_B_functional2D<T>, domain, levelOfDomain, fields);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> subtract(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> aMinusB =
        generateMultiLevelScalarField2D<T>(A.getQgs(), domain, levelOfDomain);

    subtract(A, B, *aMinusB, domain, levelOfDomain);

    return aMinusB;
}

/* *************** subtractInPlace ****************************************** */

template <typename T>
void subtractInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(new A_minus_B_inplace_functional2D<T>, domain, levelOfDomain, A, B);
}

/* *************** multiply ****************************************** */

template <typename T>
void multiply(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aTimesB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelScalarField2D<T> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aTimesB);
    applyProcessingFunctional(new A_times_B_functional2D<T>, domain, levelOfDomain, fields);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> multiply(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> aTimesB =
        generateMultiLevelScalarField2D<T>(A.getQgs(), domain, levelOfDomain);

    multiply(A, B, *aTimesB, domain, levelOfDomain);

    return aTimesB;
}

/* *************** multiplyInPlace ****************************************** */

template <typename T>
void multiplyInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(new A_times_B_inplace_functional2D<T>, domain, levelOfDomain, A, B);
}

/* *************** multiply by scalar ****************************************** */

template <typename T>
void multiply(
    MultiLevelScalarField2D<T> &A, T alpha, MultiLevelScalarField2D<T> &aTimesAlpha,
    const Box2D &domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new A_times_alpha_functional2D<T>(alpha), domain, levelOfDomain, A, aTimesAlpha);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> multiply(
    MultiLevelScalarField2D<T> &A, T alpha, const Box2D &domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> aTimesAlpha =
        generateMultiLevelScalarField2D<T>(A.getQgs(), domain, levelOfDomain);

    multiply(A, alpha, *aTimesAlpha, domain, levelOfDomain);

    return aTimesAlpha;
}

/* *************** multiplyInPlace by scalar ****************************************** */

template <typename T>
void multiplyInPlace(
    MultiLevelScalarField2D<T> &A, T alpha, const Box2D &domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new A_times_alpha_inplace_functional2D<T>(alpha), domain, levelOfDomain, A);
}

/* *************** divide ****************************************** */

template <typename T>
void divide(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B,
    MultiLevelScalarField2D<T> &aDivideB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelScalarField2D<T> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aDivideB);
    applyProcessingFunctional(new A_dividedBy_B_functional2D<T>, domain, levelOfDomain, fields);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> divide(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> aDivideB =
        generateMultiLevelScalarField2D<T>(A.getQgs(), domain, levelOfDomain);

    divide(A, B, *aDivideB, domain, levelOfDomain);

    return aDivideB;
}

/* *************** divide ****************************************** */

template <typename T>
void divideInPlace(
    MultiLevelScalarField2D<T> &A, MultiLevelScalarField2D<T> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(
        new A_dividedBy_B_inplace_functional2D<T>, domain, levelOfDomain, A, B);
}

/* ******************************************************************* */
/* *************** PART III. Multi-block wrappers: Tensor-field ******* */
/* ******************************************************************* */

/* ========================= copy ============================ */
template <typename T, int nDim>
void copy(
    MultiLevelTensorField2D<T, nDim> &from, const Box2D &fromDomain, plint levelOfFromDomain,
    MultiLevelTensorFieldForOutput2D<T, nDim> &to, const Box2D &toDomain, plint levelOfToDomain)
{
    PLB_ASSERT(from.getNumLevels() == to.getNumLevels() && 
        "MultiLevelTensorField2D (from) must have the save number of levels as the MultiLevelTensorFieldForOutput2D (to)")

    for (plint iA = 0; iA < from.getNumLevels(); ++iA) {
        Box2D currentFromDomain =
            (iA - levelOfFromDomain >= 0)
                ? fromDomain.multiply(util::intTwoToThePower(iA - levelOfFromDomain))
                : fromDomain.divide(util::intTwoToThePower(levelOfFromDomain - iA));

        Box2D currentToDomain =
            (iA - levelOfToDomain >= 0)
                ? toDomain.multiply(util::intTwoToThePower(iA - levelOfToDomain))
                : toDomain.divide(util::intTwoToThePower(levelOfToDomain - iA));

        copy(from.getLevel(iA), currentFromDomain, to.getLevel(iA), currentToDomain);
    }
}

/* ========================= copy with the same from and to domains ============================ */
template <typename T, int nDim>
void copy(
    MultiLevelTensorField2D<T, nDim> &from, MultiLevelTensorFieldForOutput2D<T, nDim> &to,
    const Box2D &domain, plint levelOfDomain)
{
    PLB_ASSERT(from.getNumLevels() == to.getNumLevels() && 
        "MultiLevelTensorField2D (from) must have the save number of levels as the MultiLevelTensorFieldForOutput2D (to)")

    for (plint iA = 0; iA < from.getNumLevels(); ++iA) {
        Box2D currentDomain = (iA - levelOfDomain >= 0)
                                  ? domain.multiply(util::intTwoToThePower(iA - levelOfDomain))
                                  : domain.divide(util::intTwoToThePower(levelOfDomain - iA));
//        applyProcessingFunctional(
//            new CopyBulkAndEnvelopeTensorFunctional2D<T, T, nDim>, currentDomain, from.getLevel(iA),
//            to.getLevel(iA));
                copy(from.getLevel(iA), to.getLevel(iA), currentDomain);
    }
}

/* *************** exportForOutput ****************************************** */

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim>> exportForOutput(
    MultiLevelTensorField2D<T, nDim> &from, const Box2D &domain, plint levelOfDomain, bool crop)
{
    std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim>> output =
        generateMultiLevelTensorFieldForOutput2D<T, nDim>(
            from.getQgs(), domain, levelOfDomain, crop);

    copy(from, *output, domain, levelOfDomain);

    return output;
}

/* *************** Extract Sub-MultiLevelTensorField *************************** */

template <typename T, int nDim>
void extractSubDomain(
    MultiLevelTensorField2D<T, nDim> &field, MultiLevelTensorField2D<T, nDim> &extractedField,
    const Box2D &domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new ExtractTensorSubDomainFunctional2D<T, nDim>, domain, levelOfDomain, field,
        extractedField);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim>> extractSubDomain(
    MultiLevelTensorField2D<T, nDim> &field, const Box2D &domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, nDim>> extractedField =
        generateMultiLevelTensorField2D<T, nDim>(field.getQgs(), domain, levelOfDomain);

    extractSubDomain(field, *extractedField, domain, levelOfDomain);

    return extractedField;
}

/* ***** Component (multilevel scalar-field) out of a multilevel-tensor-field *** */

template <typename T, int nDim>
void extractComponent(
    MultiLevelTensorField2D<T, nDim> &tensorField, MultiLevelScalarField2D<T> &component,
    const Box2D &domain, plint levelOfDomain, int iComponent)
{
    applyProcessingFunctional(
        new ExtractTensorComponentFunctional2D<T, nDim>(iComponent), domain, levelOfDomain,
        component, tensorField);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelScalarField2D<T>> extractComponent(
    MultiLevelTensorField2D<T, nDim> &tensorField, const Box2D &domain, plint levelOfDomain,
    int iComponent)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> component =
        generateMultiLevelScalarField2D<T>(tensorField.getQgs(), domain, levelOfDomain);
    extractComponent(tensorField, *component, domain, levelOfDomain, iComponent);
    return component;
}

/* *************** add ****************************************** */

template <typename T, int nDim>
void add(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aPlusB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelTensorField2D<T, nDim> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aPlusB);
    applyProcessingFunctional(
        new Tensor_A_plus_B_functional2D<T, nDim>, domain, levelOfDomain, fields);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim>> add(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, nDim>> aPlusB =
        generateMultiLevelTensorField2D<T, nDim>(A.getQgs(), domain, levelOfDomain);

    add(A, B, *aPlusB, domain, levelOfDomain);

    return aPlusB;
}

/* *************** addInPlace ****************************************** */

template <typename T, int nDim>
void addInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(
        new Tensor_A_plus_B_inplace_functional2D<T, nDim>, domain, levelOfDomain, A, B);
}

/* *************** subtract ****************************************** */

template <typename T, int nDim>
void subtract(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aMinusB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelTensorField2D<T, nDim> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aMinusB);
    applyProcessingFunctional(
        new Tensor_A_minus_B_functional2D<T, nDim>, domain, levelOfDomain, fields);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim>> subtract(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, nDim>> aMinusB =
        generateMultiLevelTensorField2D<T, nDim>(A.getQgs(), domain, levelOfDomain);

    subtract(A, B, *aMinusB, domain, levelOfDomain);

    return aMinusB;
}

/* *************** subtractInPlace ****************************************** */

template <typename T, int nDim>
void subtractInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(
        new Tensor_A_minus_B_inplace_functional2D<T, nDim>, domain, levelOfDomain, A, B);
}

/* *************** multiply ****************************************** */

template <typename T, int nDim>
void multiply(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aTimesB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelTensorField2D<T, nDim> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aTimesB);
    applyProcessingFunctional(
        new Tensor_A_times_B_functional2D<T, nDim>, domain, levelOfDomain, fields);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim>> multiply(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, nDim>> aTimesB =
        generateMultiLevelTensorField2D<T, nDim>(A.getQgs(), domain, levelOfDomain);

    multiply(A, B, *aTimesB, domain, levelOfDomain);

    return aTimesB;
}

/* *************** multiplyInPlace ****************************************** */

template <typename T, int nDim>
void multiplyInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(
        new Tensor_A_times_B_inplace_functional2D<T, nDim>, domain, levelOfDomain, A, B);
}

/* *************** multiply by scalar ****************************************** */

template <typename T, int nDim>
void multiply(
    MultiLevelTensorField2D<T, nDim> &A, T alpha, MultiLevelTensorField2D<T, nDim> &aTimesAlpha,
    const Box2D &domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new Tensor_A_times_alpha_functional2D<T, nDim>(alpha), domain, levelOfDomain, A,
        aTimesAlpha);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim>> multiply(
    MultiLevelTensorField2D<T, nDim> &A, T alpha, const Box2D &domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, nDim>> aTimesAlpha =
        generateMultiLevelTensorField2D<T, nDim>(A.getQgs(), domain, levelOfDomain);

    multiply(A, alpha, *aTimesAlpha, domain, levelOfDomain);

    return aTimesAlpha;
}

/* *************** multiplyInPlace by scalar ****************************************** */

template <typename T, int nDim>
void multiplyInPlace(
    MultiLevelTensorField2D<T, nDim> &A, T alpha, const Box2D &domain, plint levelOfDomain)
{
    applyProcessingFunctional(
        new Tensor_A_times_alpha_inplace_functional2D<T, nDim>(alpha), domain, levelOfDomain, A);
}

/* *************** divide ****************************************** */

template <typename T, int nDim>
void divide(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B,
    MultiLevelTensorField2D<T, nDim> &aDivideB, const Box2D &domain, plint levelOfDomain)
{
    std::vector<MultiLevelTensorField2D<T, nDim> *> fields;
    fields.push_back(&A);
    fields.push_back(&B);
    fields.push_back(&aDivideB);
    applyProcessingFunctional(
        new Tensor_A_dividedBy_B_functional2D<T, nDim>, domain, levelOfDomain, fields);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim>> divide(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, nDim>> aDivideB =
        generateMultiLevelTensorField2D<T, nDim>(A.getQgs(), domain, levelOfDomain);

    divide(A, B, *aDivideB, domain, levelOfDomain);

    return aDivideB;
}

/* *************** divide ****************************************** */

template <typename T, int nDim>
void divideInPlace(
    MultiLevelTensorField2D<T, nDim> &A, MultiLevelTensorField2D<T, nDim> &B, const Box2D &domain,
    plint levelOfDomain)
{
    applyProcessingFunctional(
        new Tensor_A_dividedBy_B_inplace_functional2D<T, nDim>, domain, levelOfDomain, A, B);
}

/* *************** Vorticity ****************************************** */

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> computeVorticity(
    MultiLevelTensorField2D<T, 2> &velocities, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> vorticity =
        generateMultiLevelScalarField2D<T>(velocities.getQgs(), domain, levelOfDomain);

    applyProcessingFunctional(
        new BulkVorticityFunctional2D<T, 2>(), domain, levelOfDomain, *vorticity,
        velocities);

    return vorticity;
}

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> computeVorticity(
    MultiLevelTensorFieldForOutput2D<T, 2> &velocity, Box2D domain, plint levelOfDomain, bool crop)
{
    std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> outputVorticity =
        generateMultiLevelScalarFieldForOutput2D<T>(velocity.getQgs(), domain, levelOfDomain, crop);

    applyProcessingFunctional(
        new BulkVorticityFunctional2D<T, 2>(), domain, levelOfDomain, *outputVorticity,
        velocity);

    return outputVorticity;
}

/* *************** Strain Rate from Velocity field ********************* */

template <typename T>
std::unique_ptr<MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n>> computeStrainRate(
    MultiLevelTensorField2D<T, 2> &velocities, Box2D domain, plint levelOfDomain)
{
    std::unique_ptr<MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n>> S =
        generateMultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n>(
            velocities.getQgs(), domain, levelOfDomain);

    applyProcessingFunctional(
        new BulkStrainRateFunctional2D<T, 2>(), domain, levelOfDomain, velocities, *S);

    return S;
}

/* *************** Q-criterion from vorticity and strain rate fields ******************** */

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> computeQcriterion(
    MultiLevelScalarField2D<T> &vorticity, MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n> &S, Box2D domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> qCriterion =
        generateMultiLevelScalarField2D<T>(vorticity.getQgs(), domain, levelOfDomain);

    std::vector<MultiLevel2D *> fields;
    fields.push_back(&vorticity);
    fields.push_back(&S);
    fields.push_back(&*qCriterion);
    applyProcessingFunctional(
        new BoxQcriterionFunctional2D<T>(), domain, levelOfDomain, fields,
        vorticity.getNumLevels());

    return qCriterion;
}

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> computeQcriterion(
    MultiLevelScalarField2D<T> &vorticity, MultiLevelTensorField2D<T, SymmetricTensorImpl<T, 2>::n> &S, Box2D domain,
    plint levelOfDomain, bool crop)
{
    std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> outputQCriterion =
        generateMultiLevelScalarFieldForOutput2D<T>(
            vorticity.getQgs(), domain, levelOfDomain, crop);

    std::vector<MultiLevel2D *> fields;
    fields.push_back(&vorticity);
    fields.push_back(&S);
    fields.push_back(&*outputQCriterion);
    applyProcessingFunctional(
        new BoxQcriterionFunctional2D<T>(), domain, levelOfDomain, fields,
        vorticity.getNumLevels());

    return outputQCriterion;
}

/* *************** lambda2-criterion from vorticity and strain rate fields ******************** */
#ifndef PLB_BGP
#ifdef PLB_USE_EIGEN

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T>> computeLambda2(
    MultiLevelTensorField2D<T, 3> &vorticity, MultiLevelTensorField2D<T, 6> &S, Box2D domain,
    plint levelOfDomain)
{
    std::unique_ptr<MultiLevelScalarField2D<T>> lambda2 =
        generateMultiLevelScalarField2D<T>(vorticity.getQgs(), domain, levelOfDomain);

    std::vector<MultiLevel2D *> fields;
    fields.push_back(&vorticity);
    fields.push_back(&S);
    fields.push_back(&*lambda2);
    applyProcessingFunctional(
        new BoxLambda2Functional3D<T>(), domain, levelOfDomain, fields, vorticity.getNumLevels());

    return lambda2;
}

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> computeLambda2(
    MultiLevelTensorField2D<T, 3> &vorticity, MultiLevelTensorField2D<T, 6> &S, Box2D domain,
    plint levelOfDomain, bool crop)
{
    std::unique_ptr<MultiLevelScalarFieldForOutput2D<T>> outputLambda2 =
        generateMultiLevelScalarFieldForOutput2D<T>(
            vorticity.getQgs(), domain, levelOfDomain, crop);

    std::vector<MultiLevel2D *> fields;
    fields.push_back(&vorticity);
    fields.push_back(&S);
    fields.push_back(&*outputLambda2);
    applyProcessingFunctional(
        new BoxLambda2Functional3D<T>(), domain, levelOfDomain, fields, vorticity.getNumLevels());

    return outputLambda2;
}
#endif
#endif

}  // namespace plb

#endif  // ML_DATA_ANALYSIS_WRAPPER_2D_HH
