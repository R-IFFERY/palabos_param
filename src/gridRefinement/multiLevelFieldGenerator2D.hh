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

#ifndef MULTI_LEVEL_FIELD_GENERATOR_2D_HH
#define MULTI_LEVEL_FIELD_GENERATOR_2D_HH

#include <map>
#include <vector>

#include "core/globalDefs.h"
#include "gridRefinement/multiLevelFieldGenerator2D.h"
#include "gridRefinement/quadtreeGridStructure.h"

namespace plb {

// ======================================================= //
// =================== Standard MultiLevels ============== //
// ======================================================= //

// ========== MultiLevelScalarField2D ==================== //
template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs)
{
    return std::unique_ptr<MultiLevelScalarField2D<T> >(new MultiLevelScalarField2D<T>(qgs));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices)
{
    return generateMultiLevelScalarField2D<T3>(lattices.getOgs());
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain)
{
    return std::unique_ptr<MultiLevelScalarField2D<T> >(
        new MultiLevelScalarField2D<T>(qgs, domain, levelOfDomain));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain)
{
    return generateMultiLevelScalarField2D<T3>(lattices.getOgs(), domain, levelOfDomain);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs, T iniVal)
{
    return std::unique_ptr<MultiLevelScalarField2D<T> >(
        new MultiLevelScalarField2D<T>(qgs, iniVal));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, T iniVal)
{
    return generateMultiLevelScalarField2D<T3>(lattices.getOgs(), iniVal);
}

template <typename T>
std::unique_ptr<MultiLevelScalarField2D<T> > generateMultiLevelScalarField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, T iniVal)
{
    return std::unique_ptr<MultiLevelScalarField2D<T> >(
        new MultiLevelScalarField2D<T>(qgs, domain, levelOfDomain, iniVal));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarField2D<T3> > generateMultiLevelScalarField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, T iniVal)
{
    return generateMultiLevelScalarField2D<T3>(lattices.getOgs(), domain, levelOfDomain, iniVal);
}

// ========== MultiLevelTensorField2D ==================== //
template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs)
{
    return std::unique_ptr<MultiLevelTensorField2D<T, nDim> >(
        new MultiLevelTensorField2D<T, nDim>(qgs));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices)
{
    return generateMultiLevelTensorField2D<T3, nDim>(lattices.getOgs());
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain)
{
    return std::unique_ptr<MultiLevelTensorField2D<T, nDim> >(
        new MultiLevelTensorField2D<T, nDim>(qgs, domain, levelOfDomain));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain)
{
    return generateMultiLevelTensorField2D<T3, nDim>(lattices.getOgs(), domain, levelOfDomain);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs, const Array<T, nDim> &iniVal)
{
    return std::unique_ptr<MultiLevelTensorField2D<T, nDim> >(
        new MultiLevelTensorField2D<T, nDim>(qgs, iniVal));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Array<T, nDim> &iniVal)
{
    return generateMultiLevelTensorField2D<T3, nDim>(lattices.getOgs(), iniVal);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain,
    const Array<T, nDim> &iniVal)
{
    return std::unique_ptr<MultiLevelTensorField2D<T, nDim> >(
        new MultiLevelTensorField2D<T, nDim>(qgs, domain, levelOfDomain, iniVal));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorField2D<T, nDim> > generateMultiLevelTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, const Array<T, nDim> &iniVal)
{
    return generateMultiLevelTensorField2D<T3, nDim>(
        lattices.getOgs(), domain, levelOfDomain, iniVal);
}

// ========== MultiLevelNTensorField2D ==================== //

template <typename T>
std::unique_ptr<MultiLevelNTensorField2D<T> > generateMultiLevelNTensorField2D(
    const QuadtreeGridStructure &qgs)
{
    return std::unique_ptr<MultiLevelNTensorField2D<T> >(new MultiLevelNTensorField2D<T>(qgs));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorField2D<T3> > generateMultiLevelNTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices)
{
    return generateMultiLevelNTensorField2D<T3>(lattices.getOgs());
}

template <typename T>
std::unique_ptr<MultiLevelNTensorField2D<T> > generateMultiLevelNTensorField2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain)
{
    return std::unique_ptr<MultiLevelNTensorField2D<T> >(
        new MultiLevelNTensorField2D<T>(qgs, domain, levelOfDomain));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorField2D<T3> > generateMultiLevelNTensorField2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain)
{
    return generateMultiLevelNTensorField2D<T3>(lattices.getOgs(), domain, levelOfDomain);
}

// ======================================================= //
// =================== Output MultiLevels ============== //
// ======================================================= //

// ========== MultiLevelScalarFieldForOutput2D ==================== //
template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > generateMultiLevelScalarFieldForOutput2D(
    const QuadtreeGridStructure &qgs, bool crop)
{
    return std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> >(
        new MultiLevelScalarFieldForOutput2D<T>(qgs, crop));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T3> > generateMultiLevelScalarFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, bool crop)
{
    return generateMultiLevelScalarFieldForOutput2D<T3>(lattices.getOgs(), crop);
}

template <typename T>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> > generateMultiLevelScalarFieldForOutput2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, bool crop)
{
    return std::unique_ptr<MultiLevelScalarFieldForOutput2D<T> >(
        new MultiLevelScalarFieldForOutput2D<T>(qgs, domain, levelOfDomain, crop));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelScalarFieldForOutput2D<T3> > generateMultiLevelScalarFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, bool crop)
{
    return generateMultiLevelScalarFieldForOutput2D<T3>(
        lattices.getOgs(), domain, levelOfDomain, crop);
}

// ========== MultiLevelTensorFieldForOutput2D ==================== //
template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim> >
    generateMultiLevelTensorFieldForOutput2D(const QuadtreeGridStructure &qgs, bool crop)
{
    return std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim> >(
        new MultiLevelTensorFieldForOutput2D<T, nDim>(qgs, crop));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T3, nDim> >
    generateMultiLevelTensorFieldForOutput2D(
        const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, bool crop)
{
    return generateMultiLevelTensorFieldForOutput2D<T3, nDim>(lattices.getOgs(), crop);
}

template <typename T, int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim> >
    generateMultiLevelTensorFieldForOutput2D(
        const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, bool crop)
{
    return std::unique_ptr<MultiLevelTensorFieldForOutput2D<T, nDim> >(
        new MultiLevelTensorFieldForOutput2D<T, nDim>(qgs, domain, levelOfDomain, crop));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3,
    int nDim>
std::unique_ptr<MultiLevelTensorFieldForOutput2D<T3, nDim> >
    generateMultiLevelTensorFieldForOutput2D(
        const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
        plint levelOfDomain, bool crop)
{
    return generateMultiLevelTensorFieldForOutput2D<T3, nDim>(
        lattices.getOgs(), domain, levelOfDomain, crop);
}

// ========== MultiLevelNTensorFieldForOutput2D ==================== //

template <typename T>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T> > generateMultiLevelNTensorFieldForOutput2D(
    const QuadtreeGridStructure &qgs, bool crop)
{
    return std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T> >(
        new MultiLevelNTensorFieldForOutput2D<T>(qgs, crop));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T3> > generateMultiLevelNTensorFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, bool crop)
{
    return generateMultiLevelNTensorFieldForOutput2D<T3>(lattices.getOgs(), crop);
}

template <typename T>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T> > generateMultiLevelNTensorFieldForOutput2D(
    const QuadtreeGridStructure &qgs, const Box2D &domain, plint levelOfDomain, bool crop)
{
    return std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T> >(
        new MultiLevelNTensorFieldForOutput2D<T>(qgs, domain, levelOfDomain, crop));
}

template <
    typename T, template <typename U> class Descriptor,
    template <typename T2, template <typename U2> class Descriptor2> class Engine, typename T3>
std::unique_ptr<MultiLevelNTensorFieldForOutput2D<T3> > generateMultiLevelNTensorFieldForOutput2D(
    const MultiLevelCoupling2D<T, Descriptor, Engine> &lattices, const Box2D &domain,
    plint levelOfDomain, bool crop)
{
    return generateMultiLevelNTensorFieldForOutput2D<T3>(
        lattices.getOgs(), domain, levelOfDomain, crop);
}

}  // namespace plb

#endif  // MULTI_LEVEL_FIELD_GENERATOR_2D_HH
