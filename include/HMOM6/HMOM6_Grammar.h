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

#ifndef MOM_HMOM6_Grammar_H
#define MOM_HMOM6_Grammar_H

#include "DictionaryTyped.h"

/**
 * @file HMOM6_Grammar.h
 * @brief Typed dictionary grammar (dictionary-parser) for the HMOM6 configuration.
 *
 * Measures with a physical dimension are converted to SI by the library (any
 * unit of that dimension is accepted). Kinetic constants whose units depend
 * on other exponents are value and units, checked by ParseConfig.
 */

namespace MOM
{

/** @brief Keywords accepted by the HMOM6 variant. */
namespace HMOM6Keys
{
using namespace OpenSMOKEpp::typed;
namespace dim = OpenSMOKEpp::units::dim;

/** @brief A kinetic constant: value followed by its units label (checked by ParseConfig). */
inline constexpr auto Measure = Record(Field("value", Real()), Field("units", Word()));
/** @brief An activation energy: any molar energy (kJ/mol, kcal/mol, J/mol, ...), read in kJ/mol
 * (input in kJ/mol is used unchanged). */
inline constexpr auto activation_energy = Quantity(dim::MolarEnergy).In("kJ/mol");

// Process and transport model switches.
inline constexpr auto HMOM6 = Key<"@HMOM6">(Boolean(), "Hybrid Method of Moments 6+1 bivariate MOMIC: on/off (default: true)").Compulsory();
inline constexpr auto NucleationModel = Key<"@NucleationModel">(Integer(), "Nucleation model: 0=off, 1=on (default: 1)");
inline constexpr auto SurfaceGrowthModel = Key<"@SurfaceGrowthModel">(Integer(), "Surface growth model: 0=off, 1=on (default: 1)");
inline constexpr auto OxidationModel = Key<"@OxidationModel">(Integer(), "Oxidation model: 0=off, 1=on (default: 1)");
inline constexpr auto CondensationModel = Key<"@CondensationModel">(Integer(), "Condensation model: 0=off, 1=on (default: 1)");
inline constexpr auto CoagulationModel = Key<"@CoagulationModel">(Integer(), "Coagulation model: 0=off, 1=on (default: 1)");
inline constexpr auto ContinuousCoagulationModel = Key<"@ContinuousCoagulationModel">(Integer(), "Continuous coagulation model: 0=off, 1=on (default: 1)");
inline constexpr auto ThermophoreticModel = Key<"@ThermophoreticModel">(Integer(), "Thermophoretic model: 0=off, 1=on (default: 1)");

// Geometry and PAH precursor configuration.
inline constexpr auto FractalDiameterModel = Key<"@FractalDiameterModel">(Integer(), "Fractal diameter model: 0=off, 1=on (default: 1)");
inline constexpr auto CollisionDiameterModel = Key<"@CollisionDiameterModel">(Integer(), "Collision diameter model: 1 or 2 (default: 2)");
inline constexpr auto PAH = Key<"@PAH">(Word(), "Species to be assumed as PAH (example: @PAH C10H8;)");

// Gas-phase coupling and radiative/transport options.
inline constexpr auto GasConsumption = Key<"@GasConsumption">(Boolean(), "Consumption (and formation) of gaseous species is accounted for (default: true)");
inline constexpr auto GasClosureDummySpecies = Key<"@GasClosureDummySpecies">(Word(), "Species to be assumed as gaseous dummy species (example: @GasClosureDummySpecies N2;)").Compulsory();
inline constexpr auto RadiativeHeatTransfer = Key<"@RadiativeHeatTransfer">(Boolean(), "Radiative heat transfer (default: true)");
inline constexpr auto PlanckCoefficient = Key<"@PlanckCoefficient">(Word(), "Calculation of Planck Coefficient: Smooke (default) | Kent | Sazhin | none");
inline constexpr auto SchmidtNumber = Key<"@SchmidtNumber">(Real(), "Schmidt number (default: 50)");
inline constexpr auto SimplifiedPAHMass = Key<"@SimplifiedPAHMass">(Boolean(), "Simplified calculation of PAH mass, based on C atoms only (default: false)");

// Particle material and surface-density parameters.
inline constexpr auto SootDensity = Key<"@SootDensity">(Quantity(dim::Density), "Density of soot particles (default: 1800 kg/m3)");
inline constexpr auto SurfaceDensity = Key<"@SurfaceDensity">(Quantity(dim::Dimensionless / dim::Area), "Surface density (default: 1.7e19 #/m2)");
inline constexpr auto SurfaceDensityCorrectionCoefficient = Key<"@SurfaceDensityCorrectionCoefficient">(Boolean(), "SurfaceDensityCorrectionCoefficient (default: false)");
inline constexpr auto SurfaceDensityCorrectionCoefficientA1 = Key<"@SurfaceDensityCorrectionCoefficientA1">(Real(), "SurfaceDensityCorrectionCoefficientA1 (default: 12.65)");
inline constexpr auto SurfaceDensityCorrectionCoefficientA2 = Key<"@SurfaceDensityCorrectionCoefficientA2">(Real(), "SurfaceDensityCorrectionCoefficientA2 (default: -0.00563 1/K)");
inline constexpr auto SurfaceDensityCorrectionCoefficientB1 = Key<"@SurfaceDensityCorrectionCoefficientB1">(Real(), "SurfaceDensityCorrectionCoefficientB1 (default: -1.38 [-])");
inline constexpr auto SurfaceDensityCorrectionCoefficientB2 = Key<"@SurfaceDensityCorrectionCoefficientB2">(Real(), "SurfaceDensityCorrectionCoefficientB2 (default: 0.00069 1/K)");

// Reaction 1: Soot-H + OH = Soot* + H2O
inline constexpr auto A1f = Key<"@A1f">(Measure, "Frequency factor reaction 1 (forward): Soot-H + OH = Soot* + H2O (default: 6.72e1 cm3,mol,s)");
inline constexpr auto A1b = Key<"@A1b">(Measure, "Frequency factor reaction 1 (backward): Soot-H + OH = Soot* + H2O (default: 6.44e-1 cm3,mol,s)");
inline constexpr auto n1f = Key<"@n1f">(Real(), "Temperature exponent reaction 1 (forward): Soot-H + OH = Soot* + H2O (default: 3.33)");
inline constexpr auto n1b = Key<"@n1b">(Real(), "Temperature exponent reaction 1 (backward): Soot-H + OH = Soot* + H2O (default: 3.79)");
inline constexpr auto E1f = Key<"@E1f">(activation_energy, "Activation energy reaction 1 (forward): Soot-H + OH = Soot* + H2O (default: 6.09 kJ/mol)");
inline constexpr auto E1b = Key<"@E1b">(activation_energy, "Activation energy reaction 1 (backward): Soot-H + OH = Soot* + H2O (default: 27.96 kJ/mol)");

// Reaction 2: Soot-H + H = Soot* + H2
inline constexpr auto A2f = Key<"@A2f">(Measure, "Frequency factor reaction 2 (forward): Soot-H + H = Soot* + H2 (default: 1e8 cm3,mol,s)");
inline constexpr auto A2b = Key<"@A2b">(Measure, "Frequency factor reaction 2 (backward): Soot-H + H = Soot* + H2 (default: 8.68e4 cm3,mol,s)");
inline constexpr auto n2f = Key<"@n2f">(Real(), "Temperature exponent reaction 2 (forward): Soot-H + H = Soot* + H2 (default: 1.80)");
inline constexpr auto n2b = Key<"@n2b">(Real(), "Temperature exponent reaction 2 (backward): Soot-H + H = Soot* + H2 (default: 2.36)");
inline constexpr auto E2f = Key<"@E2f">(activation_energy, "Activation energy reaction 2 (forward): Soot-H + H = Soot* + H2 (default: 68.42 kJ/mol)");
inline constexpr auto E2b = Key<"@E2b">(activation_energy, "Activation energy reaction 2 (backward): Soot-H + H = Soot* + H2 (default: 25.46 kJ/mol)");

// Reaction 3: Soot-H = Soot* + H
inline constexpr auto A3f = Key<"@A3f">(Measure, "Frequency factor reaction 3 (forward): Soot-H = Soot* + H (default: 1.13e16 cm3,mol,s)");
inline constexpr auto A3b = Key<"@A3b">(Measure, "Frequency factor reaction 3 (backward): Soot-H = Soot* + H (default: 4.17e13 cm3,mol,s)");
inline constexpr auto n3f = Key<"@n3f">(Real(), "Temperature exponent reaction 3 (forward): Soot-H = Soot* + H (default: -0.06)");
inline constexpr auto n3b = Key<"@n3b">(Real(), "Temperature exponent reaction 3 (backward): Soot-H = Soot* + H (default: 0.15)");
inline constexpr auto E3f = Key<"@E3f">(activation_energy, "Activation energy reaction 3 (forward): Soot-H = Soot* + H (default: 476.05 kJ/mol)");
inline constexpr auto E3b = Key<"@E3b">(activation_energy, "Activation energy reaction 3 (backward): Soot-H = Soot* + H (default: 0 kJ/mol)");

// Reaction 4: Soot* + C2H2 => Soot-H
inline constexpr auto A4 = Key<"@A4">(Measure, "Frequency factor reaction 4: Soot* + C2H2 => Soot-H (default: 2.52e9 cm3,mol,s)");
inline constexpr auto n4 = Key<"@n4">(Real(), "Temperature exponent reaction 4: Soot* + C2H2 => Soot-H (default: 1.10)");
inline constexpr auto E4 = Key<"@E4">(activation_energy, "Activation energy reaction 4: Soot* + C2H2 => Soot-H (default: 17.13 kJ/mol)");

// Reaction 5: Soot* + O2 => Soot-H + 2CO
inline constexpr auto A5 = Key<"@A5">(Measure, "Frequency factor reaction 5: Soot* + O2 => Soot-H + 2CO (default: 2.20e12 cm3,mol,s)");
inline constexpr auto n5 = Key<"@n5">(Real(), "Temperature exponent reaction 5: Soot* + O2 => Soot-H + 2CO (default: 0)");
inline constexpr auto E5 = Key<"@E5">(activation_energy, "Activation energy reaction 5: Soot* + O2 => Soot-H + 2CO (default: 31.38 kJ/mol)");

// Reaction 6: Soot-H + OH => Soot-H + CO
inline constexpr auto Efficiency6 = Key<"@Efficiency6">(Real(), "Efficiency reaction 6: Soot-H + OH => Soot-H + CO (default: 0.13)");

// Sticking coefficient.
inline constexpr auto StickingCoefficientModel = Key<"@StickingCoefficientModel">(Word(), "Sticking coefficient model: constant (default) | pah-dependent");
inline constexpr auto StickingCoefficientConstant = Key<"@StickingCoefficientConstant">(Real(), "Sticking coefficient constant: dimensionless for the constant model (default: 2e-3), in kmol4/kg4 for the pah-dependent model (default: 1.5e-11)");

// Diagnostics.
inline constexpr auto DebugMode = Key<"@DebugMode">(Boolean(), "Debug mode (default: false)");

// namespace MOM
} // namespace HMOM6Keys

/**
 * @struct HMOM6_Grammar
 * @brief Typed grammar of the dictionary keywords accepted by the HMOM6 variant.
 */
struct HMOM6_Grammar : OpenSMOKEpp::typed::Grammar<HMOM6_Grammar>
{
    static constexpr std::string_view display_name = "HMOM6";

    static constexpr auto keys = []
    {
        namespace k = HMOM6Keys;
        return OpenSMOKEpp::typed::Keys(k::HMOM6,
                                        k::NucleationModel,
                                        k::SurfaceGrowthModel,
                                        k::OxidationModel,
                                        k::CondensationModel,
                                        k::CoagulationModel,
                                        k::ContinuousCoagulationModel,
                                        k::ThermophoreticModel,
                                        k::FractalDiameterModel,
                                        k::CollisionDiameterModel,
                                        k::PAH,
                                        k::GasConsumption,
                                        k::GasClosureDummySpecies,
                                        k::RadiativeHeatTransfer,
                                        k::PlanckCoefficient,
                                        k::SchmidtNumber,
                                        k::SimplifiedPAHMass,
                                        k::SootDensity,
                                        k::SurfaceDensity,
                                        k::SurfaceDensityCorrectionCoefficient,
                                        k::SurfaceDensityCorrectionCoefficientA1,
                                        k::SurfaceDensityCorrectionCoefficientA2,
                                        k::SurfaceDensityCorrectionCoefficientB1,
                                        k::SurfaceDensityCorrectionCoefficientB2,
                                        k::A1f,
                                        k::A1b,
                                        k::n1f,
                                        k::n1b,
                                        k::E1f,
                                        k::E1b,
                                        k::A2f,
                                        k::A2b,
                                        k::n2f,
                                        k::n2b,
                                        k::E2f,
                                        k::E2b,
                                        k::A3f,
                                        k::A3b,
                                        k::n3f,
                                        k::n3b,
                                        k::E3f,
                                        k::E3b,
                                        k::A4,
                                        k::n4,
                                        k::E4,
                                        k::A5,
                                        k::n5,
                                        k::E5,
                                        k::Efficiency6,
                                        k::StickingCoefficientModel,
                                        k::StickingCoefficientConstant,
                                        k::DebugMode);
    }();
};

} // namespace MOM

#endif // MOM_HMOM6_Grammar_H
