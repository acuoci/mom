/*-----------------------------------------------------------------------*\
|    ___                   ____  __  __  ___  _  _______                  |
|   / _ \ _ __   ___ _ __ / ___||  \/  |/ _ \| |/ / ____| _     _         |
|  | | | | '_ \ / _ \ '_ \\___ \| |\/| | | | | ' /|  _| _| |_ _| |_       |
|  | |_| | |_) |  __/ | | |___) | |  | | |_| | . \| |__|_   _|_   _|      |
|   \___/| .__/ \___|_| |_|____/|_|  |_|\___/|_|\_\_____||_|   |_|        |
|        |_|                                                              |
|                                                                         |
|   Author: Alberto Cuoci <alberto.cuoci@polimi.it>                       |
|   CRECK Modeling Lab <https://www.creckmodeling.polimi.it>              |
|   Department of Chemistry, Materials, and Chemical Engineering          |
|   Politecnico di Milano                                                 |
|   P.zza Leonardo da Vinci 32, 20133 Milano                              |
|                                                                         |
|-------------------------------------------------------------------------|
|                                                                         |
|   This file is part of the OpenSMOKEpp library.                         |
|                                                                         |
|   Copyright (C) 2026 Alberto Cuoci, Benedetta Franzelli                 |
|                                                                         |
|   OpenSMOKEpp is free software: you can redistribute it and/or modify   |
|   it under the terms of the GNU General Public License as published by  |
|   the Free Software Foundation, either version 3 of the License, or     |
|   (at your option) any later version.                                   |
|                                                                         |
|   OpenSMOKEpp is distributed in the hope that it will be useful,        |
|   but WITHOUT ANY WARRANTY; without even the implied warranty of        |
|   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         |
|   GNU General Public License for more details.                          |
|                                                                         |
|   You should have received a copy of the GNU General Public License     |
|   along with OpenSMOKEpp. If not, see <https://www.gnu.org/licenses/>.  |
|                                                                         |
\*-----------------------------------------------------------------------*/

#ifndef MOM_ThreeEquations_Grammar_H
#define MOM_ThreeEquations_Grammar_H

#include "DictionaryTyped.h"

/**
 * @file ThreeEquations_Grammar.h
 * @brief Typed dictionary grammar (dictionary-parser) for the three equations configuration.
 *
 * Measures with a physical dimension are converted to SI by the library (any
 * unit of that dimension is accepted). Kinetic constants whose units depend
 * on other exponents are value and units, checked by ParseConfig.
 */

namespace MOM
{

/** @brief Keywords accepted by the ThreeEquations variant. */
namespace ThreeEquationsKeys
{
using namespace OpenSMOKEpp::typed;
namespace dim = OpenSMOKEpp::units::dim;

/** @brief A kinetic constant: value followed by its units label (checked by ParseConfig). */
inline constexpr auto Measure = Record(Field("value", Real()), Field("units", Word()));
inline constexpr auto ThreeEquations = Key<"@ThreeEquations">(Boolean(), "Three equations model: on/off (default: true)").Compulsory();

// Process and transport model switches.
inline constexpr auto NucleationModel = Key<"@NucleationModel">(Integer(), "Nucleation model: 0=off, 1=on (default: 1)");
inline constexpr auto SurfaceGrowthModel = Key<"@SurfaceGrowthModel">(Integer(), "Surface growth model: 0=off, 1=on (default: 1)");
inline constexpr auto OxidationModel = Key<"@OxidationModel">(Integer(), "Oxidation model: 0=off, 1=on (default: 1)");
inline constexpr auto CondensationModel = Key<"@CondensationModel">(Integer(), "Condensation model: 0=off, 1=on (default: 1)");
inline constexpr auto CoagulationModel = Key<"@CoagulationModel">(Integer(), "Coagulation model: 0=off, 1=on (default: 1)");
inline constexpr auto ThermophoreticModel = Key<"@ThermophoreticModel">(Integer(), "Thermophoretic model: 0=off, 1=on (default: 1)");
inline constexpr auto SurfaceChemistryModel = Key<"@SurfaceChemistryModel">(Word(), "Surface chemistry model (RC-PAH (default) | HMOM)");

// PAH precursor and gas coupling.
inline constexpr auto PAH = Key<"@PAH">(Word(), "Species to be assumed as PAH (example: @PAH C10H8;)").Compulsory();
inline constexpr auto GasClosureDummySpecies = Key<"@GasClosureDummySpecies">(Word(), "Species to be assumed as gaseous dummy species (example: @GasClosureDummySpecies N2;)").Compulsory();
inline constexpr auto GasConsumption = Key<"@GasConsumption">(Boolean(), "Consumption of gaseous species is accounted for (default: true)").Compulsory();

// Radiation and transport options.
inline constexpr auto RadiativeHeatTransfer = Key<"@RadiativeHeatTransfer">(Boolean(), "Radiative heat transfer (default: true)");
inline constexpr auto PlanckCoefficient = Key<"@PlanckCoefficient">(Word(), "Calculation of Planck Coefficient: Smooke (default) | Kent | Sazhin | none");
inline constexpr auto SchmidtNumber = Key<"@SchmidtNumber">(Real(), "Schmidt number (default: 50)");

// Soot material properties.
inline constexpr auto SootDensity = Key<"@SootDensity">(Quantity(dim::Density), "Density of soot particles (default: 1800 kg/m3)");
inline constexpr auto SimplifiedPAHMass = Key<"@SimplifiedPAHMass">(Boolean(), "Simplified calculation of PAH mass, based on C atoms only (default: false)");

// Collision enhancement factors.
inline constexpr auto epsNucleation = Key<"@epsNucleation">(Real(), "Collision enhancement factor for nucleation");
inline constexpr auto epsCondensation = Key<"@epsCondensation">(Real(), "Collision enhancement factor for condensation");
inline constexpr auto epsCoagulation = Key<"@epsCoagulation">(Real(), "Collision enhancement factor for coagulation");
inline constexpr auto CorrectionCoefficientPAHPAH = Key<"@CorrectionCoefficientPAHPAH">(Real(), "Correction coefficient for PAH-PAH nucleation kernel (from HMOM, default: 4.4)");

// Numerical floor for regularized property calculation.
inline constexpr auto MinimumNs = Key<"@MinimumNs">(Quantity(dim::NumberDensity), "Minimum Ns for the calculation of soot properties (default: 1e6 #/m3)");

// Dimer concentration model.
inline constexpr auto DimerModel = Key<"@DimerModel">(Word(), "Dimer concentration model (qssa-rodrigues)");

// Sticking coefficient.
inline constexpr auto StickingCoefficientModel = Key<"@StickingCoefficientModel">(Word(), "Sticking coefficient model (constant (default) | pah-dependent)");
inline constexpr auto StickingCoefficientConstant = Key<"@StickingCoefficientConstant">(Real(), "Sticking coefficient constant, dimensionless in case of constant (default 2e-3), in kmol4/kg4 in case of pah-dependent (default 1.5e-11)");

// Diagnostics.
inline constexpr auto DebugMode = Key<"@DebugMode">(Boolean(), "Debug mode (default: false)");

// namespace MOM
} // namespace ThreeEquationsKeys

/**
 * @struct ThreeEquations_Grammar
 * @brief Typed grammar of the dictionary keywords accepted by the ThreeEquations variant.
 */
struct ThreeEquations_Grammar : OpenSMOKEpp::typed::Grammar<ThreeEquations_Grammar>
{
    static constexpr std::string_view display_name = "three equations";

    static constexpr auto keys = []
    {
        namespace k = ThreeEquationsKeys;
        return OpenSMOKEpp::typed::Keys(k::ThreeEquations,
                                        k::NucleationModel,
                                        k::SurfaceGrowthModel,
                                        k::OxidationModel,
                                        k::CondensationModel,
                                        k::CoagulationModel,
                                        k::ThermophoreticModel,
                                        k::SurfaceChemistryModel,
                                        k::PAH,
                                        k::GasClosureDummySpecies,
                                        k::GasConsumption,
                                        k::RadiativeHeatTransfer,
                                        k::PlanckCoefficient,
                                        k::SchmidtNumber,
                                        k::SootDensity,
                                        k::SimplifiedPAHMass,
                                        k::epsNucleation,
                                        k::epsCondensation,
                                        k::epsCoagulation,
                                        k::CorrectionCoefficientPAHPAH,
                                        k::MinimumNs,
                                        k::DimerModel,
                                        k::StickingCoefficientModel,
                                        k::StickingCoefficientConstant,
                                        k::DebugMode);
    }();
};

} // namespace MOM

#endif // MOM_ThreeEquations_Grammar_H
