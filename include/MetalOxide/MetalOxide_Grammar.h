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

#ifndef MOM_MetalOxide_Grammar_H
#define MOM_MetalOxide_Grammar_H

#include "DictionaryTyped.h"

/**
 * @file MetalOxide_Grammar.h
 * @brief Typed dictionary grammar (dictionary-parser) for the metal oxide configuration.
 *
 * Measures with a physical dimension are converted to SI by the library (any
 * unit of that dimension is accepted). Kinetic constants whose units depend
 * on other exponents are value and units, checked by ParseConfig.
 */

namespace MOM
{

/** @brief Keywords accepted by the MetalOxide variant. */
namespace MetalOxideKeys
{
using namespace OpenSMOKEpp::typed;
namespace dim = OpenSMOKEpp::units::dim;

/** @brief A kinetic constant: value followed by its units label (checked by ParseConfig). */
inline constexpr auto Measure = Record(Field("value", Real()), Field("units", Word()));
inline constexpr auto MetalOxide = Key<"@MetalOxide">(Boolean(), "Solid oxide model: on/off (default: true)");

// Process models
inline constexpr auto NucleationModel = Key<"@NucleationModel">(Word(), "Nucleation model: 0=off, 1=binary, 2=fixed-cluster (default: 1)");
inline constexpr auto ClosureModel = Key<"@ClosureModel">(Word(), "Source-term closure for coagulation, condensation, and sintering: monodisperse | lognormal (default: monodisperse)");
inline constexpr auto SinteringModel = Key<"@SinteringModel">(Integer(), "Sintering model: 0=off, 1=on (default: 1)");
inline constexpr auto CoagulationModel = Key<"@CoagulationModel">(Integer(), "Coagulation model: 0=off, 1=on (default: 1)");
inline constexpr auto CondensationModel = Key<"@CondensationModel">(Integer(), "Condensation model: 0=off, 1=on (default: 1)");
inline constexpr auto ThermophoreticModel = Key<"@ThermophoreticModel">(Integer(), "Thermophoretic model: 0=off, 1=on (default: 1)");

// Precursor, material, and gas coupling
inline constexpr auto Precursor = Key<"@Precursor">(Word(), "Gas-phase precursor species (example: @Precursor H4O4TI;)").Compulsory();
inline constexpr auto SolidName = Key<"@SolidName">(Word(), "Solid product name/label (default: TiO2)");
inline constexpr auto SolidMolecularWeight = Key<"@SolidMolecularWeight">(Quantity(dim::MolarMass), "Solid formula-unit molecular weight (kg/kmol). Default: 79.866 kg/kmol");
inline constexpr auto SolidDensity = Key<"@SolidDensity">(Quantity(dim::Density), "Solid density (kg/m3 or g/cm3). Default: 4230 kg/m3");
inline constexpr auto SolidFormulaUnitsPerPrecursor = Key<"@SolidFormulaUnitsPerPrecursor">(Real(), "Solid formula units formed per precursor molecule. Default: 1");
inline constexpr auto GasClosureDummySpecies = Key<"@GasClosureDummySpecies">(Word(), "Gas species used for optional mass closure (example: @GasClosureDummySpecies N2;)").Compulsory();
inline constexpr auto GasConsumption = Key<"@GasConsumption">(Boolean(), "Account for gas-phase species consumption (default: false)").Compulsory();
inline constexpr auto GasStoichiometry = Key<"@GasStoichiometry">(Word(), "Explicit gas stoichiometry per precursor, e.g. TiOH4:-1,H2O:2");
inline constexpr auto GasStoichiometryMassTolerance = Key<"@GasStoichiometryMassTolerance">(Real(), "Relative mass-balance tolerance for explicit gas stoichiometry (default: 1e-3)");

// Sintering kinetics
inline constexpr auto As = Key<"@As">(Measure, "Sintering time prefactor, in s/K^ns/m^4 (units label: s,K,m). Default: 7.44e16");
inline constexpr auto ns = Key<"@ns">(Real(), "Sintering temperature exponent. Default: 1");
inline constexpr auto Ts = Key<"@Ts">(Quantity(dim::TemperatureDifference), "Sintering activation temperature (K). Default: 31000. K");

// Sintering options
inline constexpr auto SinteringDeferred = Key<"@SinteringDeferred">(Boolean(), "Defer the sintering source term to a separate update (default: false)");
inline constexpr auto SinteringDpMinimum = Key<"@SinteringDpMinimum">(Quantity(dim::Length), "Sintering minimum diameter. Default: 2e-9 m");
inline constexpr auto SinteringTauMinimum = Key<"@SinteringTauMinimum">(Quantity(dim::Time), "Sintering minimum time. Default: 1e-10 s");
inline constexpr auto SinteringKMaximum = Key<"@SinteringKMaximum">(Quantity(dim::Frequency), "Sintering maximum relative rate. Default: 1e6 1/s");

// Additional options
inline constexpr auto SchmidtNumber = Key<"@SchmidtNumber">(Real(), "Schmidt number (default: 50)");
inline constexpr auto MinimumFormulaUnits = Key<"@MinimumFormulaUnits">(Integer(), "Minimum solid formula units (default: 2)");
inline constexpr auto NucleatedParticleFormulaUnits = Key<"@NucleatedParticleFormulaUnits">(Integer(), "Number of solid formula units in the nucleated particle (default: 5)");

// Numerical floors for property reconstruction
inline constexpr auto MinimumNs = Key<"@MinimumNs">(Quantity(dim::NumberDensity), "Minimum number density for solid particle property reconstruction (default: 1e3 #/m3)");
inline constexpr auto MinimumFv = Key<"@MinimumFv">(Real(), "Minimum solid volume fraction for particle property reconstruction (default: 1e-16)");

// Debug mode
inline constexpr auto DebugMode = Key<"@DebugMode">(Boolean(), "Debug mode (default: false)");

// namespace MOM
} // namespace MetalOxideKeys

/**
 * @struct MetalOxide_Grammar
 * @brief Typed grammar of the dictionary keywords accepted by the MetalOxide variant.
 */
struct MetalOxide_Grammar : OpenSMOKEpp::typed::Grammar<MetalOxide_Grammar>
{
    static constexpr std::string_view display_name = "metal oxide";

    static constexpr auto keys = []
    {
        namespace k = MetalOxideKeys;
        return OpenSMOKEpp::typed::Keys(k::MetalOxide,
                                        k::NucleationModel,
                                        k::ClosureModel,
                                        k::SinteringModel,
                                        k::CoagulationModel,
                                        k::CondensationModel,
                                        k::ThermophoreticModel,
                                        k::Precursor,
                                        k::SolidName,
                                        k::SolidMolecularWeight,
                                        k::SolidDensity,
                                        k::SolidFormulaUnitsPerPrecursor,
                                        k::GasClosureDummySpecies,
                                        k::GasConsumption,
                                        k::GasStoichiometry,
                                        k::GasStoichiometryMassTolerance,
                                        k::As,
                                        k::ns,
                                        k::Ts,
                                        k::SinteringDeferred,
                                        k::SinteringDpMinimum,
                                        k::SinteringTauMinimum,
                                        k::SinteringKMaximum,
                                        k::SchmidtNumber,
                                        k::MinimumFormulaUnits,
                                        k::NucleatedParticleFormulaUnits,
                                        k::MinimumNs,
                                        k::MinimumFv,
                                        k::DebugMode);
    }();
};

} // namespace MOM

#endif // MOM_MetalOxide_Grammar_H
