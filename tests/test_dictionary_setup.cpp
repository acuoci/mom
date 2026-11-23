/*-----------------------------------------------------------------------*\
|   MOM Library - Dictionary setup regression test                        |
\*-----------------------------------------------------------------------*/

// ParseConfig is a function template. This test instantiates it with the
// dictionaries it parses, so it must see the header-only .tpp bodies even
// when the linked MOM target exposes the precompiled-library macro.
#if defined(MOM_COMPILED_LIBRARY)
#undef MOM_COMPILED_LIBRARY
#endif

#include "MOM/MOM.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <iomanip>
#include <memory>
#include <sstream>
#include <unordered_map>
#include <utility>

#if !defined(MOM_USE_DICTIONARY)
#error "test_dictionary_setup.cpp must be built only with MOM_USE_DICTIONARY enabled"
#endif

namespace
{

// The values of a test dictionary, written as dictionary text and parsed by
// the dictionary-parser library, so ParseConfig reads a real dictionary.
struct FakeDictionary
{
    std::unordered_map<std::string, bool> bools;
    std::unordered_map<std::string, int> ints;
    std::unordered_map<std::string, double> doubles;
    std::unordered_map<std::string, std::string> strings;
    std::unordered_map<std::string, std::pair<double, std::string>> measures;
    std::shared_ptr<OpenSMOKEpp::DictionaryManager> manager;

    /** @brief Parses the values (once) and returns the dictionary. */
    OpenSMOKEpp::Dictionary& dictionary()
    {
        if (!manager)
        {
            std::ostringstream text;
            text << std::setprecision(17);
            text << "Dictionary test\n{\n";
            for (const auto& [key, value] : bools)    text << "    " << key << " " << (value ? "true" : "false") << ";\n";
            for (const auto& [key, value] : ints)     text << "    " << key << " " << value << ";\n";
            for (const auto& [key, value] : doubles)  text << "    " << key << " " << value << ";\n";
            for (const auto& [key, value] : strings)  text << "    " << key << " " << value << ";\n";
            for (const auto& [key, value] : measures) text << "    " << key << " " << value.first << " " << value.second << ";\n";
            text << "}\n";
            manager = std::make_shared<OpenSMOKEpp::DictionaryManager>();
            manager->ReadDictionariesFromString(text.str(), "test-dictionary");
        }
        return (*manager)("test");
    }
};

MOM::BasicThermoData buildSootThermo()
{
    MOM::BasicThermoData th;
    th.names = {"H", "OH", "O2", "H2", "H2O", "C2H2", "N2"};
    th.mw    = {1.008, 17.008, 31.999, 2.016, 18.015, 26.038, 28.014};
    th.nc    = {0, 0, 0, 0, 0, 2, 0};
    th.nh    = {1, 1, 0, 2, 2, 2, 0};
    th.no    = {0, 1, 2, 0, 1, 0, 0};
    th.nn    = {0, 0, 0, 0, 0, 0, 2};
    th.nti   = {0, 0, 0, 0, 0, 0, 0};
    return th;
}

MOM::BasicThermoData buildMetalOxideThermo()
{
    MOM::BasicThermoData th;
    th.names = {"TiOH4", "N2"};
    th.mw    = {115.899, 28.014};
    th.nc    = {0, 0};
    th.nh    = {4, 0};
    th.no    = {4, 2};
    th.nn    = {0, 2};
    th.nti   = {1, 0};
    return th;
}

MOM::BasicThermoData buildMetalOxideGasThermo()
{
    MOM::BasicThermoData th;
    th.names = {"TiOH4", "H2O", "N2"};
    th.mw    = {115.899, 18.015, 28.014};
    th.nc    = {0, 0, 0};
    th.nh    = {4, 2, 0};
    th.no    = {4, 1, 0};
    th.nn    = {0, 0, 2};
    th.nti   = {1, 0, 0};
    return th;
}

FakeDictionary buildHMOMDictionary()
{
    FakeDictionary dict;

    dict.bools["@HMOM"] = true;
    dict.bools["@GasConsumption"] = false;
    dict.bools["@RadiativeHeatTransfer"] = false;
    dict.bools["@SimplifiedPAHMass"] = true;

    dict.ints["@NucleationModel"] = 0;
    dict.ints["@SurfaceGrowthModel"] = 1;
    dict.ints["@OxidationModel"] = 0;
    dict.ints["@CondensationModel"] = 1;
    dict.ints["@CoagulationModel"] = 0;
    dict.ints["@ContinuousCoagulationModel"] = 1;
    dict.ints["@ThermophoreticModel"] = 0;
    dict.ints["@FractalDiameterModel"] = 0;
    dict.ints["@CollisionDiameterModel"] = 1;

    dict.doubles["@SchmidtNumber"] = 42.5;
    dict.doubles["@StickingCoefficientConstant"] = 0.01;
    dict.doubles["@Efficiency6"] = 0.25;

    dict.strings["@PAH"] = "C2H2";
    dict.strings["@GasClosureDummySpecies"] = "none";
    dict.strings["@PlanckCoefficient"] = "none";
    dict.strings["@StickingCoefficientModel"] = "constant";

    dict.measures["@SootDensity"] = {2.0, "g/cm3"};
    dict.measures["@SurfaceDensity"] = {2.0, "#/cm2"};
    dict.measures["@A1f"] = {10.0, "cm3,mol,s"};
    dict.measures["@E1f"] = {20.0, "kJ/mol"};

    return dict;
}

FakeDictionary buildThreeEquationsDictionary()
{
    FakeDictionary dict;

    dict.bools["@ThreeEquations"] = true;
    dict.bools["@GasConsumption"] = false;
    dict.bools["@RadiativeHeatTransfer"] = false;
    dict.bools["@SimplifiedPAHMass"] = true;

    dict.ints["@NucleationModel"] = 0;
    dict.ints["@SurfaceGrowthModel"] = 1;
    dict.ints["@OxidationModel"] = 0;
    dict.ints["@CondensationModel"] = 1;
    dict.ints["@CoagulationModel"] = 0;
    dict.ints["@ThermophoreticModel"] = 0;

    dict.doubles["@SchmidtNumber"] = 41.0;
    dict.doubles["@epsNucleation"] = 2.0;
    dict.doubles["@epsCondensation"] = 3.0;
    dict.doubles["@epsCoagulation"] = 4.0;
    dict.doubles["@StickingCoefficientConstant"] = 0.02;
    dict.doubles["@CorrectionCoefficientPAHPAH"] = 1.5;

    dict.strings["@PAH"] = "C2H2";
    dict.strings["@GasClosureDummySpecies"] = "none";
    dict.strings["@PlanckCoefficient"] = "none";
    dict.strings["@SurfaceChemistryModel"] = "hmom";
    dict.strings["@DimerModel"] = "qssa-rodrigues";
    dict.strings["@StickingCoefficientModel"] = "constant";

    dict.measures["@SootDensity"] = {1.9, "g/cm3"};
    dict.measures["@MinimumNs"] = {2.0, "#/cm3"};

    return dict;
}

FakeDictionary buildBrookesMossDictionary()
{
    FakeDictionary dict;

    dict.bools["@BrookesMoss"] = true;
    dict.bools["@GasConsumption"] = true;
    dict.bools["@RadiativeHeatTransfer"] = false;

    dict.ints["@SurfaceGrowthModel"] = 1;
    dict.ints["@CoagulationModel"] = 0;
    dict.ints["@ThermophoreticModel"] = 0;

    dict.doubles["@SchmidtNumber"] = 40.0;
    dict.doubles["@Cbeta"] = 0.5;
    dict.doubles["@EtaColl"] = 0.06;
    dict.doubles["@Coxid"] = 0.02;
    dict.doubles["@NucleationExponent"] = 1.2;
    dict.doubles["@SurfaceGrowthExponent1"] = 1.1;
    dict.doubles["@SurfaceGrowthExponent2"] = 0.9;

    dict.strings["@NucleationModel"] = "BrookesMoss";
    dict.strings["@OxidationModel"] = "none";
    dict.strings["@Precursors"] = "C2H2";
    dict.strings["@SurfaceGrowthSpecies"] = "C2H2";
    dict.strings["@GasClosureDummySpecies"] = "none";
    dict.strings["@PlanckCoefficient"] = "none";

    dict.measures["@SootDensity"] = {1.8, "g/cm3"};
    dict.measures["@SootParticleDiameter"] = {2.0, "nm"};
    dict.measures["@SootParticleMolecularWeight"] = {150.0, "kg/kmol"};
    dict.measures["@NsNorm"] = {3.0, "#/cm3"};
    dict.measures["@Calpha"] = {55.0, "1/s"};
    dict.measures["@Talpha"] = {21001.0, "K"};
    dict.measures["@Cgamma"] = {11701.0, "kg*m/kmol/s"};
    dict.measures["@Tgamma"] = {12101.0, "K"};
    dict.measures["@Comega"] = {106.0, "kg*m/kmol/sqrt(K)/s"};

    return dict;
}

FakeDictionary buildMetalOxideDictionary()
{
    FakeDictionary dict;

    dict.bools["@MetalOxide"] = true;
    dict.bools["@GasConsumption"] = false;
    dict.bools["@SinteringDeferred"] = true;

    dict.ints["@SinteringModel"] = 0;
    dict.ints["@CoagulationModel"] = 1;
    dict.ints["@CondensationModel"] = 0;
    dict.ints["@ThermophoreticModel"] = 0;
    dict.ints["@MinimumFormulaUnits"] = 3;
    dict.ints["@NucleatedParticleFormulaUnits"] = 6;

    dict.doubles["@SchmidtNumber"] = 39.0;
    dict.doubles["@MinimumFv"] = 1.e-20;
    dict.doubles["@ns"] = 1.25;
    dict.doubles["@SolidFormulaUnitsPerPrecursor"] = 2.0;

    dict.strings["@Precursor"] = "TiOH4";
    dict.strings["@SolidName"] = "GenericOxide";
    dict.strings["@GasClosureDummySpecies"] = "none";
    dict.strings["@NucleationModel"] = "fixed-cluster";
    dict.strings["@ClosureModel"] = "monodisperse";

    dict.measures["@SolidMolecularWeight"] = {100.0, "kg/kmol"};
    dict.measures["@SolidDensity"] = {4.5, "g/cm3"};
    dict.measures["@SinteringDpMinimum"] = {3.0, "nm"};
    dict.measures["@SinteringTauMinimum"] = {1.e-8, "s"};
    dict.measures["@SinteringKMaximum"] = {1.e9, "1/s"};
    dict.measures["@As"] = {8.0e16, "s,K,m"};
    dict.measures["@Ts"] = {32000.0, "K"};
    dict.measures["@MinimumNs"] = {4.0, "#/cm3"};

    return dict;
}

FakeDictionary buildMetalOxideGasDictionary()
{
    FakeDictionary dict;

    dict.bools["@MetalOxide"] = true;
    dict.bools["@GasConsumption"] = true;

    dict.strings["@Precursor"] = "TiOH4";
    dict.strings["@GasClosureDummySpecies"] = "none";
    dict.strings["@NucleationModel"] = "binary";
    dict.strings["@GasStoichiometry"] = "\"TiOH4:-1,H2O:2\"";

    return dict;
}

void require(bool condition, const char* message)
{
    if (!condition)
        throw std::runtime_error(message);
}

void requireNear(double value, double expected, const char* message)
{
    const double scale = std::max({1.0, std::abs(value), std::abs(expected)});
    if (std::abs(value - expected) > 1.e-12 * scale)
        throw std::runtime_error(message);
}

bool containsLabel(const std::vector<std::string>& labels, std::string_view wanted)
{
    return std::find(labels.begin(), labels.end(), wanted) != labels.end();
}

void checkHMOMDictionarySetup()
{
    const auto thermo = buildSootThermo();

    auto parse_dict = buildHMOMDictionary();
    auto cfg = MOM::HMOM<MOM::BasicThermoData>::ParseConfig(parse_dict.dictionary());

    require(cfg.has_value(), "HMOM ParseConfig returned an unexpected error");
    require(cfg->is_active, "@HMOM was not parsed");
    require(cfg->pah_species == "C2H2", "HMOM @PAH was not parsed");
    require(cfg->nucleation_model    == MOM::NucleationModel::Off,    "HMOM @NucleationModel was not parsed");
    require(cfg->oxidation_model     == MOM::OxidationModel::Off,     "HMOM @OxidationModel was not parsed");
    require(cfg->coagulation_model   == MOM::CoagulationModel::Off,   "HMOM @CoagulationModel was not parsed");
    require(cfg->thermophoretic_model == MOM::ThermophoreticModel::Off, "HMOM @ThermophoreticModel was not parsed");
    require(!cfg->gas_consumption, "HMOM @GasConsumption was not parsed");
    require(!cfg->radiative_heat_transfer, "HMOM @RadiativeHeatTransfer was not parsed");
    requireNear(cfg->soot_density_kg_m3, 2000.0, "HMOM @SootDensity unit conversion failed");
    requireNear(cfg->surface_density_per_m2, 2.0e4, "HMOM @SurfaceDensity unit conversion failed");
    requireNear(cfg->schmidt_number, 42.5, "HMOM @SchmidtNumber was not parsed");
    requireNear(cfg->A1f, 10.0, "HMOM @A1f was not parsed");
    requireNear(cfg->E1f, 20.0, "HMOM @E1f was not parsed");

    auto setup_dict = buildHMOMDictionary();
    auto model = MOM::MakeAnyMomentMethod<MOM::BasicThermoData>(thermo, "HMOM");
    MOM::SetupFromDictionary(model, setup_dict.dictionary());


    const auto& hmom = std::get<MOM::HMOM<MOM::BasicThermoData>>(model);
    require(hmom.is_active(), "HMOM model was not activated");
    require(hmom.precursor_species() == "C2H2", "HMOM PAH species was not applied");
    require(hmom.nucleation_model() == MOM::NucleationModel::Off,  "HMOM nucleation flag was not applied");
    require(hmom.oxidation_model()   == MOM::OxidationModel::Off,  "HMOM oxidation flag was not applied");
    require(hmom.coagulation_model() == MOM::CoagulationModel::Off, "HMOM coagulation flag was not applied");
    require(hmom.thermophoretic_model() == MOM::ThermophoreticModel::Off, "HMOM thermophoretic flag was not applied");
    require(!hmom.gas_consumption(), "HMOM gas-consumption flag was not applied");
    require(!hmom.radiative_heat_transfer(), "HMOM radiation flag was not applied");
    requireNear(hmom.particle_density(), 2000.0, "HMOM soot density was not applied");
    requireNear(hmom.schmidt_number(), 42.5, "HMOM Schmidt number was not applied");
}

void checkThreeEquationsDictionarySetup()
{
    const auto thermo = buildSootThermo();

    auto parse_dict = buildThreeEquationsDictionary();
    auto cfg = MOM::ThreeEquations<MOM::BasicThermoData>::ParseConfig(parse_dict.dictionary());

    require(cfg.has_value(), "ThreeEquations ParseConfig returned an unexpected error");
    require(cfg->is_active, "ThreeEquations activation flag was not parsed");
    require(cfg->pah_species == "C2H2", "ThreeEquations @PAH was not parsed");
    require(cfg->nucleation_model    == MOM::NucleationModel::Off,    "ThreeEquations @NucleationModel was not parsed");
    require(cfg->oxidation_model     == MOM::OxidationModel::Off,     "ThreeEquations @OxidationModel was not parsed");
    require(cfg->coagulation_model   == MOM::CoagulationModel::Off,   "ThreeEquations @CoagulationModel was not parsed");
    require(cfg->thermophoretic_model == MOM::ThermophoreticModel::Off, "ThreeEquations @ThermophoreticModel was not parsed");
    require(!cfg->gas_consumption, "ThreeEquations @GasConsumption was not parsed");
    require(!cfg->radiative_heat_transfer, "ThreeEquations @RadiativeHeatTransfer was not parsed");
    requireNear(cfg->soot_density_kg_m3, 1900.0, "ThreeEquations @SootDensity conversion failed");
    requireNear(cfg->ns_minimum_per_m3, 2.0e6, "ThreeEquations @MinimumNs conversion failed");
    requireNear(cfg->schmidt_number, 41.0, "ThreeEquations @SchmidtNumber was not parsed");

    auto setup_dict = buildThreeEquationsDictionary();
    auto model = MOM::MakeAnyMomentMethod<MOM::BasicThermoData>(thermo, "ThreeEquations");
    MOM::SetupFromDictionary(model, setup_dict.dictionary());


    const auto& te = std::get<MOM::ThreeEquations<MOM::BasicThermoData>>(model);
    require(te.is_active(), "ThreeEquations model was not activated");
    require(te.precursor_species() == "C2H2", "ThreeEquations PAH species was not applied");
    require(te.nucleation_model() == MOM::NucleationModel::Off,  "ThreeEquations nucleation flag was not applied");
    require(te.oxidation_model()   == MOM::OxidationModel::Off,  "ThreeEquations oxidation flag was not applied");
    require(te.coagulation_model() == MOM::CoagulationModel::Off, "ThreeEquations coagulation flag was not applied");
    require(te.thermophoretic_model() == MOM::ThermophoreticModel::Off, "ThreeEquations thermophoretic flag was not applied");
    require(!te.gas_consumption(), "ThreeEquations gas-consumption flag was not applied");
    require(!te.radiative_heat_transfer(), "ThreeEquations radiation flag was not applied");
    requireNear(te.particle_density(), 1900.0, "ThreeEquations soot density was not applied");
    requireNear(te.schmidt_number(), 41.0, "ThreeEquations Schmidt number was not applied");
}

void checkBrookesMossDictionarySetup()
{
    const auto thermo = buildSootThermo();

    auto parse_dict = buildBrookesMossDictionary();
    auto cfg = MOM::BrookesMoss<MOM::BasicThermoData>::ParseConfig(parse_dict.dictionary());

    require(cfg.has_value(), "BrookesMoss ParseConfig returned an unexpected error");
    require(cfg->is_active, "BrookesMoss activation flag was not parsed");
    require(cfg->precursors_species == "C2H2", "BrookesMoss @Precursors was not parsed");
    require(cfg->surface_growth_species == "C2H2", "BrookesMoss @SurfaceGrowthSpecies was not parsed");
    require(cfg->nucleation_model    == MOM::NucleationModel::Standard,  "BrookesMoss @NucleationModel was not parsed");
    require(cfg->oxidation_model     == MOM::OxidationModel::Off,        "BrookesMoss @OxidationModel was not parsed");
    require(cfg->coagulation_model   == MOM::CoagulationModel::Off,      "BrookesMoss @CoagulationModel was not parsed");
    require(cfg->thermophoretic_model == MOM::ThermophoreticModel::Off,  "BrookesMoss @ThermophoreticModel was not parsed");
    require(cfg->gas_consumption, "BrookesMoss @GasConsumption was not parsed");
    require(!cfg->radiative_heat_transfer, "BrookesMoss @RadiativeHeatTransfer was not parsed");
    requireNear(cfg->soot_density_kg_m3, 1800.0, "BrookesMoss @SootDensity conversion failed");
    requireNear(cfg->soot_particle_diameter_m, 2.e-9, "BrookesMoss @SootParticleDiameter conversion failed");
    requireNear(cfg->ns_norm, 3.0e6, "BrookesMoss @NsNorm conversion failed");
    requireNear(cfg->schmidt_number, 40.0, "BrookesMoss @SchmidtNumber was not parsed");

    auto setup_dict = buildBrookesMossDictionary();
    auto model = MOM::MakeAnyMomentMethod<MOM::BasicThermoData>(thermo, "BrookesMoss");
    MOM::SetupFromDictionary(model, setup_dict.dictionary());


    const auto& bm = std::get<MOM::BrookesMoss<MOM::BasicThermoData>>(model);
    require(bm.is_active(), "BrookesMoss model was not activated");
    require(bm.precursor_species() == "C2H2", "BrookesMoss precursor species was not applied");
    require(bm.sg_species() == "C2H2", "BrookesMoss surface-growth species was not applied");
    require(bm.nucleation_model() == MOM::NucleationModel::Standard, "BrookesMoss nucleation flag was not applied");
    require(bm.oxidation_model()   == MOM::OxidationModel::Off,       "BrookesMoss oxidation flag was not applied");
    require(bm.coagulation_model() == MOM::CoagulationModel::Off,     "BrookesMoss coagulation flag was not applied");
    require(bm.thermophoretic_model() == MOM::ThermophoreticModel::Off, "BrookesMoss thermophoretic flag was not applied");
    require(bm.gas_consumption(), "BrookesMoss gas-consumption flag was not applied");
    require(!bm.radiative_heat_transfer(), "BrookesMoss radiation flag was not applied");
    requireNear(bm.particle_density(), 1800.0, "BrookesMoss soot density was not applied");
    requireNear(bm.schmidt_number(), 40.0, "BrookesMoss Schmidt number was not applied");
}

void checkMetalOxideDictionarySetup()
{
    const auto thermo = buildMetalOxideThermo();

    auto parse_dict = buildMetalOxideDictionary();
    auto cfg = MOM::MetalOxide<MOM::BasicThermoData>::ParseConfig(parse_dict.dictionary());

    require(cfg.has_value(), "MetalOxide ParseConfig returned an unexpected error");
    require(cfg->is_active, "MetalOxide activation flag was not parsed");
    require(cfg->precursor_species == "TiOH4", "MetalOxide @Precursor was not parsed");
    require(cfg->solid_name == "GenericOxide", "MetalOxide @SolidName was not parsed");
    requireNear(cfg->solid_molecular_weight_kg_kmol, 100.0,
                "MetalOxide @SolidMolecularWeight was not parsed");
    requireNear(cfg->solid_density_kg_m3, 4500.0, "MetalOxide @SolidDensity conversion failed");
    requireNear(cfg->solid_formula_units_per_precursor, 2.0,
                "MetalOxide @SolidFormulaUnitsPerPrecursor was not parsed");
    require(cfg->nucleation_model == "fixed-cluster", "MetalOxide @NucleationModel was not parsed");
    require(cfg->closure_model == "monodisperse", "MetalOxide @ClosureModel was not parsed");
    require(cfg->sintering_model == 0, "MetalOxide @SinteringModel was not parsed");
    require(cfg->coagulation_model == 1, "MetalOxide @CoagulationModel was not parsed");
    require(cfg->condensation_model == 0, "MetalOxide @CondensationModel was not parsed");
    require(cfg->thermophoretic_model == MOM::ThermophoreticModel::Off, "MetalOxide @ThermophoreticModel was not parsed");
    require(!cfg->gas_consumption, "MetalOxide @GasConsumption was not parsed");
    require(cfg->sintering_deferred, "MetalOxide @SinteringDeferred was not parsed");
    requireNear(cfg->sintering_dp_min_m, 3.e-9, "MetalOxide @SinteringDpMinimum conversion failed");
    requireNear(cfg->ns_minimum_per_m3, 4.e6, "MetalOxide @MinimumNs conversion failed");
    requireNear(cfg->schmidt_number, 39.0, "MetalOxide @SchmidtNumber was not parsed");

    auto setup_dict = buildMetalOxideDictionary();
    auto model = MOM::MakeAnyMomentMethod<MOM::BasicThermoData>(thermo, "MetalOxide");
    MOM::SetupFromDictionary(model, setup_dict.dictionary());


    const auto& metaloxide = std::get<MOM::MetalOxide<MOM::BasicThermoData>>(model);
    require(metaloxide.is_active(), "MetalOxide model was not activated");
    require(metaloxide.precursor_species() == "TiOH4", "MetalOxide precursor species was not applied");
    require(metaloxide.solid_name() == "GenericOxide", "MetalOxide solid name was not applied");
    requireNear(metaloxide.solid_molecular_weight(), 100.0, "MetalOxide solid molecular weight was not applied");
    requireNear(metaloxide.solid_density(), 4500.0, "MetalOxide solid density was not applied");
    requireNear(metaloxide.solid_formula_units_per_precursor(), 2.0,
                "MetalOxide formula units per precursor was not applied");
    require(metaloxide.nucleation_model()  == MOM::NucleationModel::Extended,  "MetalOxide nucleation flag was not applied");
    require(metaloxide.closure_model() == MOM::MetalOxide<MOM::BasicThermoData>::ClosureModel::Monodisperse,
            "MetalOxide closure model was not applied");
    require(metaloxide.sintering_model()   == MOM::SinteringModel::Off,         "MetalOxide sintering flag was not applied");
    require(metaloxide.coagulation_model() == MOM::CoagulationModel::Standard,  "MetalOxide coagulation flag was not applied");
    require(metaloxide.condensation_model()== MOM::CondensationModel::Off,      "MetalOxide condensation flag was not applied");
    require(metaloxide.thermophoretic_model() == MOM::ThermophoreticModel::Off, "MetalOxide thermophoretic flag was not applied");
    require(!metaloxide.gas_consumption(), "MetalOxide gas-consumption flag was not applied");
    requireNear(metaloxide.schmidt_number(), 39.0, "MetalOxide Schmidt number was not applied");
}

void checkMetalOxideLognormalDictionarySetup()
{
    const auto thermo = buildMetalOxideThermo();

    auto parse_dict = buildMetalOxideDictionary();
    parse_dict.strings["@ClosureModel"] = "lognormal";
    parse_dict.bools["@SinteringDeferred"] = false;

    auto cfg = MOM::MetalOxide<MOM::BasicThermoData>::ParseConfig(parse_dict.dictionary());
    require(cfg.has_value(), "MetalOxide lognormal ParseConfig returned an unexpected error");
    require(cfg->closure_model == "lognormal", "MetalOxide @ClosureModel lognormal was not parsed");
    require(!cfg->sintering_deferred,
            "MetalOxide @SinteringDeferred false was not parsed for lognormal setup");

    auto setup_dict = buildMetalOxideDictionary();
    setup_dict.strings["@ClosureModel"] = "lognormal";
    setup_dict.bools["@SinteringDeferred"] = false;

    auto model = MOM::MakeAnyMomentMethod<MOM::BasicThermoData>(thermo, "MetalOxide");
    MOM::SetupFromDictionary(model, setup_dict.dictionary());

    const auto& metaloxide = std::get<MOM::MetalOxide<MOM::BasicThermoData>>(model);
    require(metaloxide.closure_model() == MOM::MetalOxide<MOM::BasicThermoData>::ClosureModel::Lognormal,
            "MetalOxide @ClosureModel lognormal was not applied");
}

void checkMetalOxideDefaultClosureDictionarySetup()
{
    const auto thermo = buildMetalOxideThermo();

    auto parse_dict = buildMetalOxideDictionary();
    parse_dict.strings.erase("@ClosureModel");

    auto cfg = MOM::MetalOxide<MOM::BasicThermoData>::ParseConfig(parse_dict.dictionary());
    require(cfg.has_value(), "MetalOxide default-closure ParseConfig returned an unexpected error");
    require(cfg->closure_model == "monodisperse",
            "MetalOxide omitted @ClosureModel did not preserve monodisperse default");

    auto setup_dict = buildMetalOxideDictionary();
    setup_dict.strings.erase("@ClosureModel");

    auto model = MOM::MakeAnyMomentMethod<MOM::BasicThermoData>(thermo, "MetalOxide");
    MOM::SetupFromDictionary(model, setup_dict.dictionary());

    const auto& metaloxide = std::get<MOM::MetalOxide<MOM::BasicThermoData>>(model);
    require(metaloxide.closure_model() == MOM::MetalOxide<MOM::BasicThermoData>::ClosureModel::Monodisperse,
            "MetalOxide omitted @ClosureModel did not apply monodisperse default");
}

void checkMetalOxideGasStoichiometrySetup()
{
    const auto thermo = buildMetalOxideGasThermo();

    auto parse_dict = buildMetalOxideGasDictionary();
    auto cfg = MOM::MetalOxide<MOM::BasicThermoData>::ParseConfig(parse_dict.dictionary());

    require(cfg.has_value(), "MetalOxide gas ParseConfig returned an unexpected error");
    require(cfg->gas_consumption, "MetalOxide gas @GasConsumption was not parsed");
    require(cfg->gas_stoichiometry.size() == 2u, "MetalOxide @GasStoichiometry was not parsed");
    require(cfg->gas_stoichiometry[0].species == "TiOH4",
            "MetalOxide first gas-stoichiometry species was not parsed");
    requireNear(cfg->gas_stoichiometry[0].coefficient, -1.0,
                "MetalOxide first gas-stoichiometry coefficient was not parsed");
    require(cfg->gas_stoichiometry[1].species == "H2O",
            "MetalOxide second gas-stoichiometry species was not parsed");
    requireNear(cfg->gas_stoichiometry[1].coefficient, 2.0,
                "MetalOxide second gas-stoichiometry coefficient was not parsed");

    auto setup_dict = buildMetalOxideGasDictionary();
    auto model = MOM::MakeAnyMomentMethod<MOM::BasicThermoData>(thermo, "MetalOxide");
    MOM::SetupFromDictionary(model, setup_dict.dictionary());

    auto& metaloxide = std::get<MOM::MetalOxide<MOM::BasicThermoData>>(model);
    require(metaloxide.gas_consumption(), "MetalOxide explicit gas-consumption flag was not applied");

    const double Y[] = {0.10, 0.0, 0.90};
    metaloxide.SetState(1500.0, 101325.0, Y);
    metaloxide.ComputeSources();

    const auto omega = metaloxide.omega_gas();
    require(omega.size() == 3u, "MetalOxide omega_gas size is wrong");
    require(omega[0] < 0.0, "MetalOxide explicit stoichiometry did not consume precursor");
    require(omega[1] > 0.0, "MetalOxide explicit stoichiometry did not produce H2O");
    requireNear(omega[1] / (-omega[0]), 2.0 * 18.015 / 115.899,
                "MetalOxide explicit gas stoichiometry produced the wrong H2O/precursor mass ratio");

    bool rejected_unbalanced = false;
    try
    {
        MOM::MetalOxide<MOM::BasicThermoData>::Config bad;
        bad.precursor_species = "TiOH4";
        bad.gas_consumption = true;
        bad.gas_stoichiometry = {{"TiOH4", -1.0}};

        MOM::MetalOxide<MOM::BasicThermoData> bad_model(thermo);
        bad_model.SetupFromConfig(bad);
    }
    catch (const std::runtime_error&)
    {
        rejected_unbalanced = true;
    }
    require(rejected_unbalanced, "MetalOxide accepted an unbalanced explicit gas stoichiometry");
}

void checkMetalOxideReporterLabels()
{
    const auto thermo = buildMetalOxideGasThermo();

    MOM::MetalOxide<MOM::BasicThermoData> model(thermo);
    model.SetPrecursor("TiOH4");
    const std::vector<MOM::MetalOxide<MOM::BasicThermoData>::GasStoichiometryTerm> stoich{
        {"TiOH4", -1.0},
        {"H2O", 2.0}
    };
    model.SetGasStoichiometry(stoich);
    model.SetGasConsumption(true);

    std::vector<std::string> labels;
    model.variant_prefix_output(
        [&labels](std::string_view label, double)
        {
            labels.emplace_back(label);
        });

    require(containsLabel(labels, "omegaTot[kg/m3/s]"),
            "MetalOxide reporter is missing total gas-source label");
    require(containsLabel(labels, "omegaPrecursor[kg/m3/s]"),
            "MetalOxide reporter is missing generic precursor gas-source label");
    require(containsLabel(labels, "omegaGas(H2O)[kg/m3/s]"),
            "MetalOxide reporter is missing generic gas-stoichiometry species label");
    require(containsLabel(labels, "closureValid[-]"),
            "MetalOxide reporter is missing lognormal closure validity label");
    require(containsLabel(labels, "closureSigmaGM[-]"),
            "MetalOxide reporter is missing lognormal mobility-width label");
    require(containsLabel(labels, "closureSigma[-]"),
            "MetalOxide reporter is missing lognormal volume-width label");
    require(containsLabel(labels, "closureM[-]"),
            "MetalOxide reporter is missing lognormal morphology-exponent label");
    require(containsLabel(labels, "closureKmean[-]"),
            "MetalOxide reporter is missing lognormal normalization label");
    require(containsLabel(labels, "closureDppMean[nm]"),
            "MetalOxide reporter is missing lognormal primary-diameter label");
    require(containsLabel(labels, "closureDcMean[nm]"),
            "MetalOxide reporter is missing lognormal collision-diameter label");
    require(!containsLabel(labels, "omegaPrec[kg/m3/s]"),
            "MetalOxide reporter still exposes deprecated omegaPrec label");
    require(!containsLabel(labels, "omegaH2O[kg/m3/s]"),
            "MetalOxide reporter still exposes fixed MetalOxide H2O label");
    require(!containsLabel(labels, "lognormalSigma[-]"),
            "MetalOxide reporter exposes an unapproved lognormal sigma alias");
}

void checkMetalOxideRequiresExplicitGasStoichiometry()
{
    const auto thermo = buildMetalOxideGasThermo();

    bool rejected_missing_stoichiometry = false;
    try
    {
        MOM::MetalOxide<MOM::BasicThermoData>::Config cfg;
        cfg.precursor_species = "TiOH4";
        cfg.gas_consumption = true;

        MOM::MetalOxide<MOM::BasicThermoData> model(thermo);
        model.SetupFromConfig(cfg);
    }
    catch (const std::runtime_error&)
    {
        rejected_missing_stoichiometry = true;
    }

    require(rejected_missing_stoichiometry,
            "MetalOxide accepted gas consumption without explicit gas stoichiometry");
}

} // namespace

void checkUnitsAndDictionaryDefaults()
{
    // Any unit of the right dimension is accepted (micrometre was not before)
    {
        auto dict = buildBrookesMossDictionary();
        dict.measures["@SootParticleDiameter"] = {2.0, "um"};
        auto cfg = MOM::BrookesMoss<MOM::BasicThermoData>::ParseConfig(dict.dictionary());
        require(cfg.has_value(), "BrookesMoss ParseConfig rejected a diameter in um");
        require(std::abs(cfg->soot_particle_diameter_m / 2.0e-6 - 1.) < 1.e-12, "BrookesMoss @SootParticleDiameter in um");
    }

    // A unit of the wrong dimension is rejected by the grammar
    {
        auto dict = buildThreeEquationsDictionary();
        dict.measures["@SootDensity"] = {1.9, "K"};
        bool rejected = false;
        try
        {
            (void)MOM::ThreeEquations<MOM::BasicThermoData>::ParseConfig(dict.dictionary());
        }
        catch (const OpenSMOKEpp::DictionaryError&)
        {
            rejected = true;
        }
        require(rejected, "ThreeEquations accepted @SootDensity in K");
    }

    // BrookesMossHall: values written in the dictionary are kept, absent ones take
    // the BM-Hall defaults (before, a value equal to the generic default was replaced)
    {
        auto dict = buildBrookesMossDictionary();
        dict.strings["@NucleationModel"] = "BrookesMossHall";
        dict.strings["@Benzene"] = "C2H2";
        dict.strings["@PhenylRadical"] = "C2H2";
        dict.measures["@SootParticleMolecularWeight"] = {144.0, "kg/kmol"};
        dict.measures.erase("@Cgamma");
        auto cfg = MOM::BrookesMoss<MOM::BasicThermoData>::ParseConfig(dict.dictionary());
        require(cfg.has_value(), "BrookesMoss ParseConfig failed with BrookesMossHall");
        requireNear(cfg->soot_particle_mw_kg_kmol, 144.0, "BM-Hall replaced an explicit @SootParticleMolecularWeight");
        requireNear(cfg->cgamma, 9000.6, "BM-Hall default of an absent @Cgamma");
        require(!cfg->apply_bmh_defaults, "ParseConfig must resolve the BM-Hall defaults");
    }

    // pah-dependent sticking: default constant 1.5e-11 kmol4/kg4
    {
        auto dict = buildThreeEquationsDictionary();
        dict.strings["@StickingCoefficientModel"] = "pah-dependent";
        dict.doubles.erase("@StickingCoefficientConstant");
        auto cfg = MOM::ThreeEquations<MOM::BasicThermoData>::ParseConfig(dict.dictionary());
        require(cfg.has_value(), "ThreeEquations ParseConfig failed with pah-dependent sticking");
        require(cfg->sticking_coeff_constant == 1.5e-11, "pah-dependent default sticking constant");
    }
}

int main()
{
    try
    {
        checkHMOMDictionarySetup();
        checkThreeEquationsDictionarySetup();
        checkBrookesMossDictionarySetup();
        checkMetalOxideDictionarySetup();
        checkMetalOxideLognormalDictionarySetup();
        checkMetalOxideDefaultClosureDictionarySetup();
        checkMetalOxideGasStoichiometrySetup();
        checkMetalOxideReporterLabels();
        checkMetalOxideRequiresExplicitGasStoichiometry();
        checkUnitsAndDictionaryDefaults();

        std::cout << "[PASS] Dictionary parsing and setup paths for all MOM variants\n";
        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "[FAIL] " << e.what() << '\n';
        return 1;
    }
}
