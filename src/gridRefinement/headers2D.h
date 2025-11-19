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

#include "gridRefinement/boxLogic2D.h"
#include "gridRefinement/couplingActionsGenerator2D.h"
#include "gridRefinement/couplingInterfaceGenerator2D.h"
#include "gridRefinement/dataAnalysisWrapper2D.h"
#include "gridRefinement/gridRefinementFunctional2D.h"
#include "gridRefinement/gridRefinementUtil2D.h"
#include "gridRefinement/multiLevel2D.h"
#include "gridRefinement/multiLevelFieldGenerator2D.h"
#include "gridRefinement/multiLevelNTensorField2D.h"
#include "gridRefinement/multiLevelScalarField2D.h"
#include "gridRefinement/multiLevelTensorField2D.h"
#include "gridRefinement/multiLevelWrapper2D.h"
#include "gridRefinement/quadtree.h"
#include "gridRefinement/quadtreeGridGenerator.h"
#include "gridRefinement/quadtreeGridStructure.h"
#include "gridRefinement/refinementCriteria2D.h"
#include "gridRefinement/rescaleEngine.h"
#include "gridRefinement/dataAnalysisFunctional2D.h"
