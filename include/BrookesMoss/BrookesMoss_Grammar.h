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
|   Copyright (C) 2026 Alberto Cuoci                                      |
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

#ifndef MOM_BrookesMoss_Grammar_H
#define MOM_BrookesMoss_Grammar_H

#include "DictionaryTyped.h"

/**
 * @file BrookesMoss_Grammar.h
 * @brief Typed dictionary grammar (dictionary-parser) for the Brookes-Moss configuration.
 *
 * Measures with a physical dimension, the model constants included, are
 * converted to SI by the library (any unit of that dimension is accepted, in
 * any order of the factors: kg*m/kmol/s/sqrt(K) = kg*m/kmol/sqrt(K)/s).
 * As in OpenSMOKE++, the dimensions of @Cgamma and @Calpha1/@Calpha2 are those
 * of the default exponents.
 */

namespace MOM
{

/** @brief Keywords accepted by the BrookesMoss variant. */
namespace BrookesMossKeys
{
using namespace OpenSMOKEpp::typed;
namespace dim = OpenSMOKEpp::units::dim;
using OpenSMOKEpp::units::Rational;

inline constexpr auto BrookesMoss = Key<"@BrookesMoss">(Boolean(), "BrookesMoss model: on/off (default: true)").Compulsory();

// Process models
inline constexpr auto NucleationModel = Key<"@NucleationModel">(Word(), "Nucleation model: 0=none, 1=BrookesMoss, 2=BrookesMossHall (default: 1)").Compulsory();
inline constexpr auto SurfaceGrowthModel = Key<"@SurfaceGrowthModel">(Integer(), "Surface growth model: 0=off, 1=on (default: 1)").Compulsory();
inline constexpr auto OxidationModel = Key<"@OxidationModel">(Word(), "Oxidation model: 0=none, 1=BrookesMoss, 2=BrookesMossHall (default: 1)").Compulsory();
inline constexpr auto CoagulationModel = Key<"@CoagulationModel">(Integer(), "Coagulation model: 0=off, 1=on (default: 1)").Compulsory();
inline constexpr auto ThermophoreticModel = Key<"@ThermophoreticModel">(Integer(), "Thermophoretic model: 0=off, 1=on (default: 0)").Compulsory();
inline constexpr auto DebugMode = Key<"@DebugMode">(Boolean(), "Enable verbose diagnostic output (default: false)");

// Gas species
inline constexpr auto Precursors = Key<"@Precursors">(Word(), "Species to be assumed as soot precursors (example: @Precursors C2H2;)").Compulsory();
inline constexpr auto SurfaceGrowthSpecies = Key<"@SurfaceGrowthSpecies">(Word(), "Species to be assumed as participating surface growth species (example: @SurfaceGrowthSpecies C2H2;)").Compulsory();
inline constexpr auto Benzene = Key<"@Benzene">(Word(), "Benzene species used by BrookesMossHall kinetics");
inline constexpr auto PhenylRadical = Key<"@PhenylRadical">(Word(), "Phenyl radical species used by BrookesMossHall kinetics");
inline constexpr auto SootParticleDiameter = Key<"@SootParticleDiameter">(Quantity(dim::Length), "Soot particle diameter (default: 1 nm)").Compulsory();
inline constexpr auto SootParticleMolecularWeight = Key<"@SootParticleMolecularWeight">(Quantity(dim::MolarMass), "Soot particle molecular weight (default: 144 kg/kmol)").Compulsory();
inline constexpr auto GasClosureDummySpecies = Key<"@GasClosureDummySpecies">(Word(), "Species to be assumed as gaseous dummy species (example: @GasClosureDummySpecies CSOOT;)").Compulsory();
inline constexpr auto GasConsumption = Key<"@GasConsumption">(Boolean(), "Consumption of gaseous species is accounted for (default: true)").Compulsory();

// Transport and radiation
inline constexpr auto RadiativeHeatTransfer = Key<"@RadiativeHeatTransfer">(Boolean(), "Radiative heat transfer (default: true)");
inline constexpr auto PlanckCoefficient = Key<"@PlanckCoefficient">(Word(), "Planck coefficient model: Smooke (default) | Kent | Sazhin | none");
inline constexpr auto SchmidtNumber = Key<"@SchmidtNumber">(Real(), "Schmidt number (default: 50)");

// Soot properties
inline constexpr auto SootDensity = Key<"@SootDensity">(Quantity(dim::Density), "Density of soot particles (default: 1800 kg/m3)");

// Brookes-Moss kinetic constants
inline constexpr auto Calpha = Key<"@Calpha">(Quantity(dim::Frequency), "Soot inception rate constant (default: 54 1/s)");
inline constexpr auto Talpha = Key<"@Talpha">(Quantity(dim::TemperatureDifference), "Activation temperature of soot inception (default: 21000 K)");
inline constexpr auto Cbeta = Key<"@Cbeta">(Real(), "Model constant for coagulation rate (default: 1)");
inline constexpr auto Cgamma = Key<"@Cgamma">(Quantity(dim::Mass * dim::Length / dim::Amount / dim::Time), "Surface growth rate scaling factor (default: 11700 kg*m/kmol/s)");
inline constexpr auto Tgamma = Key<"@Tgamma">(Quantity(dim::TemperatureDifference), "Activation temperature of surface growth (default: 12100 K)");
inline constexpr auto Comega = Key<"@Comega">(Quantity(dim::Mass * dim::Length / dim::Amount / dim::Time / dim::Temperature.pow(Rational::make(1, 2))), "Oxidation model constant (default: 105.8125 kg*m/kmol/sqrt(K)/s)");
inline constexpr auto EtaColl = Key<"@EtaColl">(Real(), "Collisional efficiency parameter (default: 0.04)");
inline constexpr auto Coxid = Key<"@Coxid">(Real(), "Oxidation rate scaling parameter (default: 0.015)");
inline constexpr auto NucleationExponent = Key<"@NucleationExponent">(Real(), "Exponent of concentration in nucleation (default: 1)");
inline constexpr auto SurfaceGrowthExponent1 = Key<"@SurfaceGrowthExponent1">(Real(), "Exponent of concentration in surface growth (default: 1)");
inline constexpr auto SurfaceGrowthExponent2 = Key<"@SurfaceGrowthExponent2">(Real(), "Exponent of mass concentration in surface growth (default: 1)");

// Number-density normalization
inline constexpr auto NsNorm = Key<"@NsNorm">(Quantity(dim::NumberDensity), "Normalization factor (default: 1e15 #/m3)");

// Brookes-Moss-Hall kinetic constants
inline constexpr auto Calpha1 = Key<"@Calpha1">(Quantity(dim::Mass * dim::Volume / (dim::Amount * dim::Amount) / dim::Time), "BrookesMossHall channel-1 inception rate constant (default: 127*10^8.88 kg*m3/kmol2/s)");
inline constexpr auto Talpha1 = Key<"@Talpha1">(Quantity(dim::TemperatureDifference), "Activation temperature of soot inception (default: 4378 K)");
inline constexpr auto Calpha2 = Key<"@Calpha2">(Quantity(dim::Mass * dim::Volume / (dim::Amount * dim::Amount) / dim::Time), "BrookesMossHall channel-2 inception rate constant (default: 178*10^9.50 kg*m3/kmol2/s)");
inline constexpr auto Talpha2 = Key<"@Talpha2">(Quantity(dim::TemperatureDifference), "Activation temperature of soot inception (default: 6390 K)");
inline constexpr auto Comega2 = Key<"@Comega2">(Quantity(dim::Mass * dim::Length / dim::Amount / dim::Time / dim::Temperature.pow(Rational::make(1, 2))), "Model constant for soot oxidation (default: 8903.51 kg*m/kmol/s/sqrt(K))");
inline constexpr auto Tomega2 = Key<"@Tomega2">(Quantity(dim::TemperatureDifference), "Activation temperature of soot oxidation (default: 19778 K)");

// namespace MOM
} // namespace BrookesMossKeys

/**
 * @struct BrookesMoss_Grammar
 * @brief Typed grammar of the dictionary keywords accepted by the BrookesMoss variant.
 */
struct BrookesMoss_Grammar : OpenSMOKEpp::typed::Grammar<BrookesMoss_Grammar>
{
    static constexpr std::string_view display_name = "Brookes-Moss";

    static constexpr auto keys = []
    {
        namespace k = BrookesMossKeys;
        return OpenSMOKEpp::typed::Keys(k::BrookesMoss,
                                        k::NucleationModel,
                                        k::SurfaceGrowthModel,
                                        k::OxidationModel,
                                        k::CoagulationModel,
                                        k::ThermophoreticModel,
                                        k::DebugMode,
                                        k::Precursors,
                                        k::SurfaceGrowthSpecies,
                                        k::Benzene,
                                        k::PhenylRadical,
                                        k::SootParticleDiameter,
                                        k::SootParticleMolecularWeight,
                                        k::GasClosureDummySpecies,
                                        k::GasConsumption,
                                        k::RadiativeHeatTransfer,
                                        k::PlanckCoefficient,
                                        k::SchmidtNumber,
                                        k::SootDensity,
                                        k::Calpha,
                                        k::Talpha,
                                        k::Cbeta,
                                        k::Cgamma,
                                        k::Tgamma,
                                        k::Comega,
                                        k::EtaColl,
                                        k::Coxid,
                                        k::NucleationExponent,
                                        k::SurfaceGrowthExponent1,
                                        k::SurfaceGrowthExponent2,
                                        k::NsNorm,
                                        k::Calpha1,
                                        k::Talpha1,
                                        k::Calpha2,
                                        k::Talpha2,
                                        k::Comega2,
                                        k::Tomega2);
    }();
};

} // namespace MOM

#endif // MOM_BrookesMoss_Grammar_H
