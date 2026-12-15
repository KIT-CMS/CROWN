#include <Math/Vector3D.h>
#include <Math/Vector4D.h>
#include <Math/VectorUtil.h>
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <array>
#include <bitset>
#include <cmath>
#include <fstream>
#include <nlohmann/json.hpp>
#include <optional>
#include <regex>
#include <triggers.hxx>
#include <utility/CorrectionManager.hxx>
#include <utility/Logger.hxx>
#include <utility/utility.hxx>
#include <utility> // from standard library

typedef std::bitset<30> IntBits;

namespace trigger {

/**
 * @brief This function tries to match an object with a trigger object. An
 * object is successfully matched, if they overlap within a given \f$\Delta R\f$
 * cone and the \f$p_T\f$ / \f$|\eta|\f$ thresholds are met. Further, the
 * trigger object ID and the trigger object filter bit are set to the correct
 * value.
 *
 * For the trigger objects, two additional quantities are stored, the ID of the
 * particle and some further information on the trigger path encoded in a
 * bitmap. The trigger object ID is encoded as follows:
 * @code
 *   1 = Jet
 *   2 = MET
 *   3 = HT
 *   4 = MHT
 *   6 = FatJet
 *   11 = Electron (PixelMatched e/gamma)
 *   22 = Photon (PixelMatch-vetoed e/gamma)
 *   13 = Muon
 *   15 = Tau
 * @endcode
 *
 * A more detailed description about the encoded additional trigger information
 * can be found in the corresponding NanoAOD producer
 * [triggerObjects_cff.py](https://github.com/cms-sw/cmssw/blob/master/PhysicsTools/NanoAOD/python/triggerObjects_cff.py)
 * It is recommended to look in the CMSSW branch that was used to produce the
 * NanoAOD version you are working with and not the master branch.
 * As an example, for Run2 (NanoAODv9) for electrons:
 *
 * Electrons                           | Value | Bit (value used in the config)
 * ------------------------------------|-------|-------
 * ignore matching                     |  -    | -1
 * no match                            |  0    | -
 * CaloIdL_TrackIdL_IsoVL              |  1    | 0
 * 1e (WPTight)                        |  2    | 1
 * 1e (WPLoose)                        |  4    | 2
 * OverlapFilter PFTau                 |  8    | 3
 * 2e                                  |  16   | 4
 * 1e-1mu                              |  32   | 5
 * 1e-1tau                             |  64   | 6
 * 3e                                  |  128  | 7
 * 2e-1mu                              |  256  | 8
 * 1e-2mu                              |  512  | 9
 * 1e (32_L1DoubleEG_AND_L1SingleEGOr) |  1024 | 10
 *
 * @param particle Lorentz vector of the object/particle that should be
 * matched to a trigger object
 * @param triggerobject_pts vector of trigger object \f$p_T\f$ values
 * @param triggerobject_etas vector of trigger object \f$\eta\f$ values
 * @param triggerobject_phis vector of trigger object \f$\phi\f$ values
 * @param triggerobject_ids vector of trigger object IDs
 * @param triggerobject_filterbits vector of trigger object filter bits.
 * Depending on the trigger object ID (e.g. electron, muon, ...), this
 * bitmap has a different meaning.
 * @param pt_threshold \f$p_T\f$ threshold value the tested object has to
 * exceed in order to be considered a match
 * @param eta_threshold \f$\eta\f$ threshold value the tested object has to
 * be below in order to be considered a match
 * @param trigger_particle_id_value trigger object ID value that should be
 * tested
 * @param trigger_bit_values list of trigger object filter bit positions that
 * should be tested. If no bit matching is desired, set this value to -1 or an
 * empty vector.
 * @param deltaR_threshold maximum \f$\Delta R\f$ value between the trigger
 * object and the tested object in order to be considered a match
 * @param triggerobject_l1pts optional trigger object L1 \f$p_T\f$ values,
 * only used if `l1pt_threshold` is not negative
 * @param l1pt_threshold minimal L1 \f$p_T\f$ of the matched trigger object,
 * negative values disable the requirement
 *
 * @return boolean value indicating whether a match was found
 */
bool matchParticle(
    const ROOT::Math::PtEtaPhiMVector &particle,
    ROOT::RVec<float> &triggerobject_pts, ROOT::RVec<float> &triggerobject_etas,
    ROOT::RVec<float> &triggerobject_phis, ROOT::RVec<int> &triggerobject_ids,
    ROOT::RVec<int> &triggerobject_filterbits, const float &pt_threshold,
    const float &eta_threshold, const int &trigger_particle_id_value,
    const std::vector<int> &trigger_bit_values, const float &deltaR_threshold,
    ROOT::RVec<float> *triggerobject_l1pts, const float &l1pt_threshold) {
    const bool use_l1pt = l1pt_threshold >= 0 && triggerobject_l1pts;
    // trigger_particle_id_value == -1: no trigger object matching
    if (trigger_particle_id_value == -1) {
        return particle.pt() > pt_threshold &&
               std::abs(particle.eta()) < eta_threshold;
    }
    Logger::get("trigger::matchParticle")->debug("Checking Triggerobjects");
    Logger::get("trigger::matchParticle")
        ->debug("Total number of triggerobjects: {}", triggerobject_pts.size());

    for (std::size_t idx = 0; idx < triggerobject_pts.size(); ++idx) {
        Logger::get("trigger::matchParticle")
            ->debug("Triggerobject Nr. {}", idx);
        auto triggerobject = ROOT::Math::RhoEtaPhiVectorF(
            0, triggerobject_etas[idx], triggerobject_phis[idx]);
        // We check the deltaR match as well as that the pt and eta of the
        // triggerobject are above the given thresholds
        bool deltaR = ROOT::Math::VectorUtil::DeltaR(triggerobject, particle) <
                      deltaR_threshold;
        bool pt = particle.pt() > pt_threshold;
        bool eta = std::abs(particle.eta()) < eta_threshold;
        // if you don't want to do bit matching here, the trigger_bit_values
        // has to be set to -1 or an empty vector
        // otherwise, check if all bits in the vector are set
        bool bit = true;
        if (!trigger_bit_values.empty()) {
            IntBits bits(triggerobject_filterbits[idx]);
            for (int bit_value : trigger_bit_values) {
                if (bit_value == -1)
                    continue;
                if (!bits.test(bit_value)) {
                    bit = false;
                    break;
                }
            }
        }
        bool id = triggerobject_ids[idx] == trigger_particle_id_value;
        bool l1pt = !use_l1pt || (*triggerobject_l1pts)[idx] >= l1pt_threshold;

        Logger::get("trigger::matchParticle")
            ->debug("-------------------------------------------------------");

        Logger::get("trigger::matchParticle")
            ->debug("deltaR_threshold: {}, Check: {}", deltaR_threshold,
                    deltaR);
        Logger::get("trigger::matchParticle")
            ->debug("deltaR value: {}",
                    ROOT::Math::VectorUtil::DeltaR(triggerobject, particle));

        Logger::get("trigger::matchParticle")
            ->debug("trigger_particle_id_value: {}, Check: {}",
                    trigger_particle_id_value, id);
        Logger::get("trigger::matchParticle")
            ->debug("id value: {}", triggerobject_ids[idx]);

        // Format vector of filter bits as string
        std::string bit_values_str = "[";
        for (size_t i = 0; i < trigger_bit_values.size(); ++i) {
            if (i > 0)
                bit_values_str += ", ";
            bit_values_str += std::to_string(trigger_bit_values[i]);
        }
        bit_values_str += "]";
        Logger::get("trigger::matchParticle")
            ->debug("trigger_bit_values: {}, Check: {}", bit_values_str, bit);
        Logger::get("trigger::matchParticle")
            ->debug("bit value: {}", IntBits(triggerobject_filterbits[idx]));

        Logger::get("trigger::matchParticle")
            ->debug("pt_threshold: {}, Check: {}", pt_threshold, pt);
        Logger::get("trigger::matchParticle")
            ->debug("pt value (trg): {}, pt value (reco): {}",
                    triggerobject_pts[idx], particle.pt());

        Logger::get("trigger::matchParticle")
            ->debug("eta_threshold: {}, Check: {}", eta_threshold, eta);
        Logger::get("trigger::matchParticle")
            ->debug("eta (trg) value: {}, eta (reco) value: {}",
                    triggerobject_etas[idx], std::abs(particle.eta()));

        Logger::get("trigger::matchParticle")
            ->debug("-------------------------------------------------------");
        Logger::get("trigger::matchParticle")
            ->debug("l1pt_threshold: {}, Check: {}", l1pt_threshold, l1pt);
        if (deltaR && bit && id && pt && eta && l1pt) {
            // remove the matching object from the object vectors so it cannot
            // be matched by the next particle as well (if there is one)
            triggerobject_pts.erase(triggerobject_pts.begin() + idx);
            triggerobject_etas.erase(triggerobject_etas.begin() + idx);
            triggerobject_phis.erase(triggerobject_phis.begin() + idx);
            triggerobject_ids.erase(triggerobject_ids.begin() + idx);
            triggerobject_filterbits.erase(triggerobject_filterbits.begin() +
                                           idx);
            if (triggerobject_l1pts)
                triggerobject_l1pts->erase(triggerobject_l1pts->begin() + idx);
            return true;
        }
    }
    return false;
};

/**
 * @brief This function tries to match an object with a trigger object. An
 * object is successfully matched, if they overlap within a given \f$\Delta R\f$
 * cone and the \f$p_T\f$ / \f$|\eta|\f$ thresholds are met. Further, the
 * trigger object ID and the trigger object filter bit are set to the correct
 * value.
 *
 * For the trigger objects, two additional quantities are stored, the ID of the
 * particle and some further information on the trigger path encoded in a
 * bitmap. The trigger object ID is encoded as follows:
 * @code
 *   1 = Jet
 *   2 = MET
 *   3 = HT
 *   4 = MHT
 *   6 = FatJet
 *   11 = Electron (PixelMatched e/gamma)
 *   22 = Photon (PixelMatch-vetoed e/gamma)
 *   13 = Muon
 *   15 = Tau
 * @endcode
 *
 * A more detailed description about the encoded additional trigger information
 * can be found in the corresponding NanoAOD producer
 * [triggerObjects_cff.py](https://github.com/cms-sw/cmssw/blob/master/PhysicsTools/NanoAOD/python/triggerObjects_cff.py)
 * It is recommended to look in the CMSSW branch that was used to produce the
 * NanoAOD version you are working with and not the master branch.
 * As an example, for Run2 (NanoAODv9) for electrons:
 *
 * Electrons                           | Value | Bit (value used in the config)
 * ------------------------------------|-------|-------
 * ignore matching                     |  -    | -1
 * no match                            |  0    | -
 * CaloIdL_TrackIdL_IsoVL              |  1    | 0
 * 1e (WPTight)                        |  2    | 1
 * 1e (WPLoose)                        |  4    | 2
 * OverlapFilter PFTau                 |  8    | 3
 * 2e                                  |  16   | 4
 * 1e-1mu                              |  32   | 5
 * 1e-1tau                             |  64   | 6
 * 3e                                  |  128  | 7
 * 2e-1mu                              |  256  | 8
 * 1e-2mu                              |  512  | 9
 * 1e (32_L1DoubleEG_AND_L1SingleEGOr) |  1024 | 10
 *
 * @param particle Lorentz vector of the object/particle that should be
 * matched to a trigger object
 * @param triggerobject_pts vector of trigger object \f$p_T\f$ values
 * @param triggerobject_etas vector of trigger object \f$\eta\f$ values
 * @param triggerobject_phis vector of trigger object \f$\phi\f$ values
 * @param triggerobject_ids vector of trigger object IDs
 * @param triggerobject_filterbits vector of trigger object filter bits.
 * Depending on the trigger object ID (e.g. electron, muon, ...), this
 * bitmap has a different meaning.
 * @param triggerobject_l1pts vector of level-1 seed \f$p_T\f$ values
 * @param pt_threshold \f$p_T\f$ threshold value the tested object has to
 * exceed in order to be considered a match
 * @param eta_threshold \f$\eta\f$ threshold value the tested object has to
 * be below in order to be considered a match
 * @param trigger_particle_id_value trigger object ID value that should be
 * tested
 * @param trigger_bit_values list of trigger object filter bit positions that
 * should be tested. If no bit matching is desired, set this value to -1 or an
 * empty vector.
 * @param l1pt_threshold minimal Level-1 seed \f$p_T\f$ of the matched trigger
 * object, negative values disable the requirement
 * @param deltaR_threshold maximum \f$\Delta R\f$ value between the trigger
 * object and the tested object in order to be considered a match
 *
 * @return boolean value indicating whether a match was found
 */
bool matchParticle(const ROOT::Math::PtEtaPhiMVector &particle,
                   ROOT::RVec<float> &triggerobject_pts,
                   ROOT::RVec<float> &triggerobject_etas,
                   ROOT::RVec<float> &triggerobject_phis,
                   ROOT::RVec<int> &triggerobject_ids,
                   ROOT::RVec<int> &triggerobject_filterbits,
                   ROOT::RVec<float> &triggerobject_l1pts,
                   const float &pt_threshold, const float &eta_threshold,
                   const int &trigger_particle_id_value,
                   const std::vector<int> &trigger_bit_values,
                   const float &l1pt_threshold, const float &deltaR_threshold) {
    // trigger_particle_id_value == -1: no trigger object matching
    if (trigger_particle_id_value == -1) {
        return particle.pt() > pt_threshold &&
               std::abs(particle.eta()) < eta_threshold;
    }
    Logger::get("trigger::matchParticle")->debug("Checking Triggerobjects");
    Logger::get("trigger::matchParticle")
        ->debug("Total number of triggerobjects: {}", triggerobject_pts.size());

    for (std::size_t idx = 0; idx < triggerobject_pts.size(); ++idx) {
        Logger::get("trigger::matchParticle")
            ->debug("Triggerobject Nr. {}", idx);
        auto triggerobject = ROOT::Math::RhoEtaPhiVectorF(
            0, triggerobject_etas[idx], triggerobject_phis[idx]);
        // We check the deltaR match as well as that the pt and eta of the
        // triggerobject are above the given thresholds
        bool deltaR = ROOT::Math::VectorUtil::DeltaR(triggerobject, particle) <
                      deltaR_threshold;
        bool pt = particle.pt() > pt_threshold;
        bool eta = std::abs(particle.eta()) < eta_threshold;
        // if you don't want to do bit matching here, the trigger_bit_values
        // has to be set to -1 or an empty vector
        // otherwise, check if all bits in the vector are set
        bool bit = true;
        if (!trigger_bit_values.empty()) {
            IntBits bits(triggerobject_filterbits[idx]);
            for (int bit_value : trigger_bit_values) {
                if (bit_value == -1)
                    continue;
                if (!bits.test(bit_value)) {
                    bit = false;
                    break;
                }
            }
        }
        bool id = triggerobject_ids[idx] == trigger_particle_id_value;
        bool l1pt = true;
        if (l1pt_threshold >= 0) {
            l1pt = triggerobject_l1pts[idx] >= l1pt_threshold;
        }

        Logger::get("trigger::matchParticle")
            ->debug("-------------------------------------------------------");

        Logger::get("trigger::matchParticle")
            ->debug("deltaR_threshold: {}, Check: {}", deltaR_threshold,
                    deltaR);
        Logger::get("trigger::matchParticle")
            ->debug("deltaR value: {}",
                    ROOT::Math::VectorUtil::DeltaR(triggerobject, particle));

        Logger::get("trigger::matchParticle")
            ->debug("trigger_particle_id_value: {}, Check: {}",
                    trigger_particle_id_value, id);
        Logger::get("trigger::matchParticle")
            ->debug("id value: {}", triggerobject_ids[idx]);
        Logger::get("trigger::matchParticle")
            ->debug("L1 threshold: {}", triggerobject_l1pts[idx]);

        // Format vector of filter bits as string
        std::string bit_values_str = "[";
        for (size_t i = 0; i < trigger_bit_values.size(); ++i) {
            if (i > 0)
                bit_values_str += ", ";
            bit_values_str += std::to_string(trigger_bit_values[i]);
        }
        bit_values_str += "]";
        Logger::get("trigger::matchParticle")
            ->debug("trigger_bit_values: {}, Check: {}", bit_values_str, bit);
        Logger::get("trigger::matchParticle")
            ->debug("bit value: {}", IntBits(triggerobject_filterbits[idx]));

        Logger::get("trigger::matchParticle")
            ->debug("pt_threshold: {}, Check: {}", pt_threshold, pt);
        Logger::get("trigger::matchParticle")
            ->debug("pt value (trg): {}, pt value (reco): {}",
                    triggerobject_pts[idx], particle.pt());

        Logger::get("trigger::matchParticle")
            ->debug("eta_threshold: {}, Check: {}", eta_threshold, eta);
        Logger::get("trigger::matchParticle")
            ->debug("eta (trg) value: {}, eta (reco) value: {}",
                    triggerobject_etas[idx], std::abs(particle.eta()));

        Logger::get("trigger::matchParticle")
            ->debug("l1pt_threshold: {}, Check: {}", l1pt_threshold, l1pt);
        Logger::get("trigger::matchParticle")
            ->debug("l1pt value (trg): {}, pt value (reco): {}",
                    triggerobject_l1pts[idx], particle.pt());

        Logger::get("trigger::matchParticle")
            ->debug("-------------------------------------------------------");
        if (deltaR && bit && id && pt && eta && l1pt) {
            // remove the matching object from the object vectors so it cannot
            // be matched by the next particle as well (if there is one)
            triggerobject_pts.erase(triggerobject_pts.begin() + idx);
            triggerobject_etas.erase(triggerobject_etas.begin() + idx);
            triggerobject_phis.erase(triggerobject_phis.begin() + idx);
            triggerobject_ids.erase(triggerobject_ids.begin() + idx);
            triggerobject_filterbits.erase(triggerobject_filterbits.begin() +
                                           idx);
            triggerobject_l1pts.erase(triggerobject_l1pts.begin() + idx);
            return true;
        }
    }
    return false;
};

namespace experimental {
/// One leg of a trigger: the particle column and its matching criteria.
struct TriggerLeg {
    std::string particle;
    float pt_threshold;
    float eta_threshold;
    int trigger_particle_id_value;
    std::vector<int> trigger_bit_values;
    float l1pt_threshold;
};

template <size_t I> using LegVector = ROOT::Math::PtEtaPhiMVector;

/// Matches all legs sequentially, since `matchParticle` consumes the trigger
/// object it matched. Stops at the first leg that is not matched.
template <size_t N>
bool MatchLegs(const std::array<TriggerLeg, N> &legs, const float &deltaR,
               const std::array<ROOT::Math::PtEtaPhiMVector, N> &p4s,
               ROOT::RVec<float> triggerobject_pts,
               ROOT::RVec<float> triggerobject_etas,
               ROOT::RVec<float> triggerobject_phis,
               const ROOT::RVec<UShort_t> &triggerobject_ids_v12,
               const ROOT::RVec<ULong64_t> &triggerobject_filterbits_v15,
               ROOT::RVec<float> triggerobject_l1pts) {
    auto triggerobject_ids =
        static_cast<ROOT::RVec<int>>(triggerobject_ids_v12);
    auto triggerobject_filterbits =
        static_cast<ROOT::RVec<int>>(triggerobject_filterbits_v15);
    for (size_t i = 0; i < N; ++i) {
        bool matched = matchParticle(
            p4s[i], triggerobject_pts, triggerobject_etas, triggerobject_phis,
            triggerobject_ids, triggerobject_filterbits, legs[i].pt_threshold,
            legs[i].eta_threshold, legs[i].trigger_particle_id_value,
            legs[i].trigger_bit_values, deltaR, &triggerobject_l1pts,
            legs[i].l1pt_threshold);
        Logger::get("trigger::experimental::ObjectFlag")
            ->debug("---> Leg {} matching: {}", i + 1, matched);
        if (!matched) {
            return false;
        }
    }
    return true;
}

template <size_t I> using LegVector = ROOT::Math::PtEtaPhiMVector;

/// Functors with a fixed arity (one Lorentz vector column per leg), as
/// required by RDataFrame's Define. `LegMatcher` only evaluates the object
/// matching, `HltLegMatcher` additionally takes the HLT path column first and
/// skips the matching if the path did not fire.
template <size_t N, typename Seq = std::make_index_sequence<N>>
struct LegMatcher;
template <size_t N, size_t... Is>
struct LegMatcher<N, std::index_sequence<Is...>> {
    std::array<TriggerLeg, N> legs;
    float deltaR_threshold;

    bool operator()(const LegVector<Is> &...particles,
                    ROOT::RVec<float> triggerobject_pts,
                    ROOT::RVec<float> triggerobject_etas,
                    ROOT::RVec<float> triggerobject_phis,
                    ROOT::RVec<UShort_t> triggerobject_ids_v12,
                    ROOT::RVec<ULong64_t> triggerobject_filterbits_v15,
                    ROOT::RVec<float> triggerobject_l1pts) const {
        return MatchLegs<N>(legs, deltaR_threshold, {particles...},
                            triggerobject_pts, triggerobject_etas,
                            triggerobject_phis, triggerobject_ids_v12,
                            triggerobject_filterbits_v15, triggerobject_l1pts);
    }
};

template <size_t N, typename Seq = std::make_index_sequence<N>>
struct HltLegMatcher;
template <size_t N, size_t... Is>
struct HltLegMatcher<N, std::index_sequence<Is...>> {
    LegMatcher<N> matcher;

    bool operator()(bool hlt_path_match, const LegVector<Is> &...particles,
                    ROOT::RVec<float> triggerobject_pts,
                    ROOT::RVec<float> triggerobject_etas,
                    ROOT::RVec<float> triggerobject_phis,
                    ROOT::RVec<UShort_t> triggerobject_ids_v12,
                    ROOT::RVec<ULong64_t> triggerobject_filterbits_v15,
                    ROOT::RVec<float> triggerobject_l1pts) const {
        Logger::get("trigger::experimental::ObjectFlag")
            ->debug("---> HLT matching: {}", hlt_path_match);
        return hlt_path_match &&
               matcher(particles..., triggerobject_pts, triggerobject_etas,
                       triggerobject_phis, triggerobject_ids_v12,
                       triggerobject_filterbits_v15, triggerobject_l1pts);
    }
};

template <size_t N>
ROOT::RDF::RNode ObjectFlagImpl(
    ROOT::RDF::RNode df, const std::string &outputname,
    const std::string &triggerobject_pt, const std::string &triggerobject_eta,
    const std::string &triggerobject_phi, const std::string &triggerobject_id,
    const std::string &triggerobject_filterbit,
    const std::string &triggerobject_l1pt,
    const std::array<TriggerLeg, N> &legs, const std::string &hlt_path,
    const float &deltaR_threshold) {
    // In nanoAODv12 the type of trigger object ID was changed to UShort_t
    // For v9 compatibility a type casting is applied
    auto [df1, triggerobject_id_column] =
        utility::Cast<ROOT::RVec<UShort_t>, ROOT::RVec<Int_t>>(
            df, triggerobject_id + "_v12", "ROOT::VecOps::RVec<UShort_t>",
            triggerobject_id);
    // In nanoAODv15 the type of trigger object ID was changed to ULong64_t
    // For v9 and v12 compatibility a type casting is applied
    auto [df2, triggerobject_filterbit_column] =
        utility::Cast<ROOT::RVec<ULong64_t>, ROOT::RVec<Int_t>>(
            df1, triggerobject_filterbit + "_v15",
            "ROOT::VecOps::RVec<ULong64_t>", triggerobject_filterbit);

    std::vector<std::string> columns;
    if (!hlt_path.empty()) {
        std::vector<std::string> matched_trigger_names;
        std::regex hlt_path_regex(hlt_path);
        for (auto &trigger : df.GetColumnNames()) {
            if (std::regex_match(trigger, hlt_path_regex)) {
                Logger::get("trigger::experimental::ObjectFlag")
                    ->debug("Found matching trigger: {} for HLT path: {}",
                            trigger, hlt_path);
                matched_trigger_names.push_back(trigger);
            }
        }
        if (matched_trigger_names.size() == 0) {
            Logger::get("trigger::experimental::ObjectFlag")
                ->debug("No matching trigger for {} found, returning false for "
                        "trigger flag {}",
                        hlt_path, outputname);
            return df2.Define(outputname, []() { return false; });
        } else if (matched_trigger_names.size() > 1) {
            Logger::get("trigger::experimental::ObjectFlag")
                ->debug("More than one matching trigger found, not "
                        "implemented yet");
            throw std::invalid_argument("received too many matching trigger "
                                        "paths, not implemented yet");
        }
        columns.push_back(matched_trigger_names[0]);
    }
    for (const auto &leg : legs) {
        columns.push_back(leg.particle);
    }
    columns.insert(columns.end(),
                   {triggerobject_pt, triggerobject_eta, triggerobject_phi,
                    triggerobject_id_column, triggerobject_filterbit_column,
                    triggerobject_l1pt});

    LegMatcher<N> matcher{legs, deltaR_threshold};
    if (hlt_path.empty()) {
        return df2.Define(outputname, matcher, columns);
    }
    return df2.Define(outputname, HltLegMatcher<N>{matcher}, columns);
}

/**
 * @brief Generic trigger flag for one to four legs. The legs are matched in
 * the given order, each one consuming the trigger object it matched (see
 * `trigger::matchParticle`). The flag is true if all legs are matched and,
 * if given, the HLT path fired.
 *
 * @param df input dataframe
 * @param outputname name of the output flag
 * @param inputs names of the input columns: first the Lorentz vector columns
 * of the N particles to be matched (N = 1, 2, 3 or 4), followed by the trigger
 * object \f$p_T\f$, \f$\eta\f$, \f$\phi\f$, ID and filter bit columns and,
 * if `l1pt_thresholds` is given, the trigger object L1 \f$p_T\f$ column
 * @param hlt_path HLT path (can be a valid regex) that has to fire. If empty,
 * only the object matching is evaluated. If no column matches the regex, the
 * flag is false for all entries; more than one match throws.
 * @param pt_thresholds per-leg \f$p_T\f$ thresholds the tested object has to
 * exceed
 * @param eta_thresholds per-leg \f$|\eta|\f$ thresholds the tested object has
 * to be below
 * @param trigger_particle_id_values per-leg trigger object ID values to test
 * @param trigger_bit_values per-leg lists of trigger object filter bit
 * positions to test. If no bit matching is desired, set this to -1 or an empty
 * vector.
 * @param deltaR_threshold maximum \f$\Delta R\f$ between trigger object and
 * tested object
 * @param l1pt_thresholds optional per-leg minimal L1 \f$p_T\f$ of the matched
 * trigger object, negative values disable the requirement for that leg
 *
 * @return a new dataframe containing the trigger flag column
 */
ROOT::RDF::RNode
ObjectFlag(ROOT::RDF::RNode df, const std::string &outputname,
           const std::vector<std::string> &inputs, const std::string &hlt_path,
           const std::vector<float> &pt_thresholds,
           const std::vector<float> &eta_thresholds,
           const std::vector<int> &trigger_particle_id_values,
           const std::vector<std::vector<int>> &trigger_bit_values,
           const float &deltaR_threshold,
           const std::vector<float> &l1pt_thresholds) {
    const size_t n_triggerobject_columns = l1pt_thresholds.empty() ? 5 : 6;
    if (inputs.size() <= n_triggerobject_columns) {
        throw std::invalid_argument("ObjectFlag: expected at least one "
                                    "particle plus the trigger object columns");
    }
    const size_t n_legs = inputs.size() - n_triggerobject_columns;
    if (pt_thresholds.size() != n_legs || eta_thresholds.size() != n_legs ||
        trigger_particle_id_values.size() != n_legs ||
        trigger_bit_values.size() != n_legs ||
        (!l1pt_thresholds.empty() && l1pt_thresholds.size() != n_legs)) {
        throw std::invalid_argument(
            "ObjectFlag: per-leg parameters do not match the number of legs");
    }
    auto make_legs = [&]<size_t N>() {
        std::array<TriggerLeg, N> legs;
        for (size_t i = 0; i < N; ++i) {
            legs[i] = {inputs[i],
                       pt_thresholds[i],
                       eta_thresholds[i],
                       trigger_particle_id_values[i],
                       trigger_bit_values[i],
                       l1pt_thresholds.empty() ? -1.f : l1pt_thresholds[i]};
        }
        return legs;
    };
    const auto &pt = inputs[n_legs];
    const auto &eta = inputs[n_legs + 1];
    const auto &phi = inputs[n_legs + 2];
    const auto &id = inputs[n_legs + 3];
    const auto &filterbit = inputs[n_legs + 4];
    // without L1 requirement the pt column is passed as an unused placeholder
    const auto &l1pt = l1pt_thresholds.empty() ? pt : inputs[n_legs + 5];
    switch (n_legs) {
    case 1:
        return ObjectFlagImpl<1>(df, outputname, pt, eta, phi, id, filterbit,
                                 l1pt, make_legs.operator()<1>(), hlt_path,
                                 deltaR_threshold);
    case 2:
        return ObjectFlagImpl<2>(df, outputname, pt, eta, phi, id, filterbit,
                                 l1pt, make_legs.operator()<2>(), hlt_path,
                                 deltaR_threshold);
    case 3:
        return ObjectFlagImpl<3>(df, outputname, pt, eta, phi, id, filterbit,
                                 l1pt, make_legs.operator()<3>(), hlt_path,
                                 deltaR_threshold);
    case 4:
        return ObjectFlagImpl<4>(df, outputname, pt, eta, phi, id, filterbit,
                                 l1pt, make_legs.operator()<4>(), hlt_path,
                                 deltaR_threshold);
    default:
        throw std::invalid_argument("ObjectFlag: only 1 to 4 legs supported");
    }
}
} // end namespace experimental

/**
 * @brief This function generates a trigger flag based on an HLT path and
 * trigger object matching for a selected object. This relies on the
 * `trigger::matchParticle` function which does the object to trigger
 * object matching test.
 *
 * @note This function is defined for single object triggers only. For double
 * object triggers be referred to the `trigger::DoubleObjectFlag` functions.
 *
 * @note If more than one matching HLT path is found, the function will
 * throw an exception, if no matching HLT path is found, the function will
 * return a dataframe with a flag with false for all entries.
 *
 * @warning This function can be considered deprecated and will be removed
 * in the future. Please use the `trigger::experimental::ObjectFlag` function
 * instead.
 *
 * @param df input dataframe
 * @param outputname name of the output flag
 * @param particle name of the column containing the Lorentz vector of the
 * object/particle that should be matched to a trigger object
 * @param triggerobject_pt name of the column containing the trigger object
 * \f$p_T\f$ values
 * @param triggerobject_eta name of the column containing the trigger object
 * \f$\eta\f$ values
 * @param triggerobject_phi name of the column containing the trigger object
 * \f$\phi\f$ values
 * @param triggerobject_id name of the column containing the trigger object
 * IDs
 * @param triggerobject_filterbit name of the column containing the trigger
 * object filter bits. Depending on the trigger object ID (e.g. electron,
 * muon, ...), this bitmap has a different meaning.
 * @param hlt_path name of the column containing the HLT path to be checked,
 * this can be a valid regex.
 * @param pt_threshold \f$p_T\f$ threshold value the tested object has to
 * exceed in order to be considered a match
 * @param eta_threshold \f$\eta\f$ threshold value the tested object has to
 * be below in order to be considered a match
 * @param trigger_particle_id_value trigger object ID value that should be
 * tested
 * @param trigger_bit_values list of trigger object filter bit positions that
 * should be tested. If no bit matching is desired, set this value to -1 or an
 * empty vector.
 * @param deltaR_threshold maximum \f$\Delta R\f$ value between the trigger
 * object and the tested object in order to be considered a match
 *
 * @return a new dataframe containing the trigger flag column
 */
ROOT::RDF::RNode SingleObjectFlag(
    ROOT::RDF::RNode df, const std::string &outputname,
    const std::string &particle, const std::string &triggerobject_pt,
    const std::string &triggerobject_eta, const std::string &triggerobject_phi,
    const std::string &triggerobject_id,
    const std::string &triggerobject_filterbit, const std::string &hlt_path,
    const float &pt_threshold, const float &eta_threshold,
    const int &trigger_particle_id_value,
    const std::vector<int> &trigger_bit_values, const float &deltaR_threshold) {
    // In nanoAODv12 the type of trigger object ID was changed to UShort_t
    // For v9 compatibility a type casting is applied
    auto [df1, triggerobject_id_column] =
        utility::Cast<ROOT::RVec<UShort_t>, ROOT::RVec<Int_t>>(
            df, triggerobject_id + "_v12", "ROOT::VecOps::RVec<UShort_t>",
            triggerobject_id);
    // In nanoAODv15 the type of trigger object ID was changed to ULong64_t
    // For v9 and v12 compatibility a type casting is applied
    auto [df2, triggerobject_filterbit_column] =
        utility::Cast<ROOT::RVec<ULong64_t>, ROOT::RVec<Int_t>>(
            df1, triggerobject_filterbit + "_v15",
            "ROOT::VecOps::RVec<ULong64_t>", triggerobject_filterbit);

    auto trigger_matching =
        [pt_threshold, eta_threshold, trigger_particle_id_value,
         trigger_bit_values, deltaR_threshold](
            bool hlt_path_match, const ROOT::Math::PtEtaPhiMVector &particle,
            ROOT::RVec<float> triggerobject_pts,
            ROOT::RVec<float> triggerobject_etas,
            ROOT::RVec<float> triggerobject_phis,
            ROOT::RVec<UShort_t> triggerobject_ids_v12,
            ROOT::RVec<ULong64_t> triggerobject_filterbits_v15) {
            auto triggerobject_ids =
                static_cast<ROOT::RVec<int>>(triggerobject_ids_v12);
            auto triggerobject_filterbits =
                static_cast<ROOT::RVec<int>>(triggerobject_filterbits_v15);

            bool match_result = false;
            if (hlt_path_match) {
                Logger::get("trigger::SingleObjectFlag")
                    ->debug("Checking triggerobject match with particle ....");
                match_result = matchParticle(
                    particle, triggerobject_pts, triggerobject_etas,
                    triggerobject_phis, triggerobject_ids,
                    triggerobject_filterbits, pt_threshold, eta_threshold,
                    trigger_particle_id_value, trigger_bit_values,
                    deltaR_threshold);
            }
            bool result = hlt_path_match & match_result;
            Logger::get("trigger::SingleObjectFlag")
                ->debug("---> HLT Matching: {}", hlt_path_match);
            Logger::get("trigger::SingleObjectFlag")
                ->debug("---> Object Matching: {}", match_result);
            Logger::get("trigger::SingleObjectFlag")
                ->debug("--->>>> result: {}", result);
            return match_result;
        };
    auto available_trigger = df.GetColumnNames();
    std::vector<std::string> matched_trigger_names;
    std::regex hlt_path_regex = std::regex(hlt_path);
    // loop over all available trigger names and check if the HLT path is
    // matching any of them
    for (auto &trigger : available_trigger) {
        if (std::regex_match(trigger, hlt_path_regex)) {
            Logger::get("trigger::SingleObjectFlag")
                ->debug("Found matching trigger: {}", trigger);
            Logger::get("trigger::SingleObjectFlag")
                ->debug("For HLT path: {}", hlt_path);
            matched_trigger_names.push_back(trigger);
        }
    }
    // if no matching trigger was found return the initial dataframe
    if (matched_trigger_names.size() == 0) {
        Logger::get("trigger::SingleObjectFlag")
            ->debug("No matching trigger for {} found, returning false for "
                    "trigger flag {}",
                    hlt_path, outputname);
        auto df3 = df2.Define(outputname, []() { return false; });
        return df3;
    } else if (matched_trigger_names.size() > 1) {
        Logger::get("trigger::SingleObjectFlag")
            ->debug(
                "More than one matching trigger found, not implemented yet");
        throw std::invalid_argument(
            "received too many matching trigger paths, not implemented yet");
    } else {
        auto df3 = df2.Define(outputname, trigger_matching,
                              {matched_trigger_names[0], particle,
                               triggerobject_pt, triggerobject_eta,
                               triggerobject_phi, triggerobject_id_column,
                               triggerobject_filterbit_column});
        return df3;
    }
}

/**
 * @brief This function generates a trigger flag based on trigger object
 * matching for a selected object. This relies on the `trigger::matchParticle`
 * function which does the object to trigger object matching test.
 *
 * @note This function is defined for single object triggers only. For double
 * object triggers be referred to the `trigger::DoubleObjectFlag` functions.
 *
 * @warning This function can be considered deprecated and will be removed
 * in the future. Please use the `trigger::experimental::ObjectFlag` function
 * instead.
 *
 * @param df input dataframe
 * @param outputname name of the output flag
 * @param particle name of the column containing the Lorentz vector of the
 * object/particle that should be matched to a trigger object
 * @param triggerobject_pt name of the column containing the trigger object
 * \f$p_T\f$ values
 * @param triggerobject_eta name of the column containing the trigger object
 * \f$\eta\f$ values
 * @param triggerobject_phi name of the column containing the trigger object
 * \f$\phi\f$ values
 * @param triggerobject_id name of the column containing the trigger object
 * IDs
 * @param triggerobject_filterbit name of the column containing the trigger
 * object filter bits. Depending on the trigger object ID (e.g. electron,
 * muon, ...), this bitmap has a different meaning.
 * @param pt_threshold \f$p_T\f$ threshold value the tested object has to
 * exceed in order to be considered a match
 * @param eta_threshold \f$\eta\f$ threshold value the tested object has to
 * be below in order to be considered a match
 * @param trigger_particle_id_value trigger object ID value that should be
 * tested
 * @param trigger_bit_values list of trigger object filter bit positions that
 * should be tested. If no bit matching is desired, set this value to -1 or an
 * empty vector.
 * @param deltaR_threshold maximum \f$\Delta R\f$ value between the trigger
 * object and the tested object in order to be considered a match
 *
 * @return a new dataframe containing the trigger flag column
 */
ROOT::RDF::RNode SingleObjectFlag(
    ROOT::RDF::RNode df, const std::string &outputname,
    const std::string &particle, const std::string &triggerobject_pt,
    const std::string &triggerobject_eta, const std::string &triggerobject_phi,
    const std::string &triggerobject_id,
    const std::string &triggerobject_filterbit, const float &pt_threshold,
    const float &eta_threshold, const int &trigger_particle_id_value,
    const std::vector<int> &trigger_bit_values, const float &deltaR_threshold) {
    // In nanoAODv12 the type of trigger object ID was changed to UShort_t
    // For v9 compatibility a type casting is applied
    auto [df1, triggerobject_id_column] =
        utility::Cast<ROOT::RVec<UShort_t>, ROOT::RVec<Int_t>>(
            df, triggerobject_id + "_v12", "ROOT::VecOps::RVec<UShort_t>",
            triggerobject_id);
    // In nanoAODv15 the type of trigger object ID was changed to ULong64_t
    // For v9 and v12 compatibility a type casting is applied
    auto [df2, triggerobject_filterbit_column] =
        utility::Cast<ROOT::RVec<ULong64_t>, ROOT::RVec<Int_t>>(
            df1, triggerobject_filterbit + "_v15",
            "ROOT::VecOps::RVec<ULong64_t>", triggerobject_filterbit);

    auto trigger_matching =
        [pt_threshold, eta_threshold, trigger_particle_id_value,
         trigger_bit_values,
         deltaR_threshold](const ROOT::Math::PtEtaPhiMVector &particle,
                           ROOT::RVec<float> triggerobject_pts,
                           ROOT::RVec<float> triggerobject_etas,
                           ROOT::RVec<float> triggerobject_phis,
                           ROOT::RVec<UShort_t> triggerobject_ids_v12,
                           ROOT::RVec<ULong64_t> triggerobject_filterbits_v15) {
            auto triggerobject_ids =
                static_cast<ROOT::RVec<int>>(triggerobject_ids_v12);
            auto triggerobject_filterbits =
                static_cast<ROOT::RVec<int>>(triggerobject_filterbits_v15);
            Logger::get("trigger::SingleObjectFlag")
                ->debug("Checking triggerobject match with particle ....");
            bool match_result = matchParticle(
                particle, triggerobject_pts, triggerobject_etas,
                triggerobject_phis, triggerobject_ids, triggerobject_filterbits,
                pt_threshold, eta_threshold, trigger_particle_id_value,
                trigger_bit_values, deltaR_threshold);
            Logger::get("trigger::SingleObjectFlag")
                ->debug("---> Matching: {}", match_result);
            return match_result;
        };

    auto df3 = df2.Define(outputname, trigger_matching,
                          {particle, triggerobject_pt, triggerobject_eta,
                           triggerobject_phi, triggerobject_id_column,
                           triggerobject_filterbit_column});
    return df3;
}

/**
 * @brief This function generates a trigger flag based on an HLT path and
 * trigger object matching for the selected objects. This relies on the
 * `trigger::matchParticle` function which does the object to trigger
 * object matching test.
 *
 * @note This function is defined for double object triggers only. For single
 * object triggers be referred to the `trigger::SingleObjectFlag` functions.
 *
 * @note If more than one matching HLT path is found, the function will
 * throw an exception, if no matching HLT path is found, the function will
 * return a dataframe with a flag with false for all entries.
 *
 * @warning This function can be considered deprecated and will be removed
 * in the future. Please use the `trigger::experimental::ObjectFlag` function
 * instead.
 *
 * @param df input dataframe
 * @param outputname name of the output flag
 * @param particle_1 name of the column containing the Lorentz vector of the
 * first object/particle that should be matched to a trigger object
 * @param particle_2 name of the column containing the Lorentz vector of the
 * second object/particle that should be matched to a trigger object
 * @param triggerobject_pt name of the column containing the trigger object
 * \f$p_T\f$ values
 * @param triggerobject_eta name of the column containing the trigger object
 * \f$\eta\f$ values
 * @param triggerobject_phi name of the column containing the trigger object
 * \f$\phi\f$ values
 * @param triggerobject_id name of the column containing the trigger object
 * IDs
 * @param triggerobject_filterbit name of the column containing the trigger
 * object filter bits. Depending on the trigger object ID (e.g. electron,
 * muon, ...), this bitmap has a different meaning.
 * @param hlt_path name of the column containing the HLT path to be checked,
 * this can be a valid regex.
 * @param pt_threshold_1 \f$p_T\f$ threshold value the first tested object
 * has to exceed in order to be considered a match
 * @param pt_threshold_2 \f$p_T\f$ threshold value the second tested object
 * has to exceed in order to be considered a match
 * @param eta_threshold_1 \f$\eta\f$ threshold value the first tested object
 * has to be below in order to be considered a match
 * @param eta_threshold_2 \f$\eta\f$ threshold value the second tested object
 * has to be below in order to be considered a match
 * @param trigger_particle_id_value_1 trigger object ID value that should be
 * tested for the first object
 * @param trigger_particle_id_value_2 trigger object ID value that should be
 * tested for the second object
 * @param trigger_bit_values_1 list of trigger object filter bit positions that
 * should be tested for the first object. If no bit matching is desired, set
 * this value to -1 or an empty vector.
 * @param trigger_bit_values_2 list of trigger object filter bit positions that
 * should be tested for the second object. If no bit matching is desired, set
 * this value to -1 or an empty vector.
 * @param deltaR_threshold maximum \f$\Delta R\f$ value between the trigger
 * object and the tested object in order to be considered a match
 *
 * @return a new dataframe containing the trigger flag column
 */
ROOT::RDF::RNode DoubleObjectFlag(
    ROOT::RDF::RNode df, const std::string &outputname,
    const std::string &particle_1, const std::string &particle_2,
    const std::string &triggerobject_pt, const std::string &triggerobject_eta,
    const std::string &triggerobject_phi, const std::string &triggerobject_id,
    const std::string &triggerobject_filterbit, const std::string &hlt_path,
    const float &pt_threshold_1, const float &pt_threshold_2,
    const float &eta_threshold_1, const float &eta_threshold_2,
    const int &trigger_particle_id_value_1,
    const int &trigger_particle_id_value_2,
    const std::vector<int> &trigger_bit_values_1,
    const std::vector<int> &trigger_bit_values_2,
    const float &deltaR_threshold) {
    // In nanoAODv12 the type of trigger object ID was changed to UShort_t
    // For v9 compatibility a type casting is applied
    auto [df1, triggerobject_id_column] =
        utility::Cast<ROOT::RVec<UShort_t>, ROOT::RVec<Int_t>>(
            df, triggerobject_id + "_v12", "ROOT::VecOps::RVec<UShort_t>",
            triggerobject_id);
    // In nanoAODv15 the type of trigger object ID was changed to ULong64_t
    // For v9 and v12 compatibility a type casting is applied
    auto [df2, triggerobject_filterbit_column] =
        utility::Cast<ROOT::RVec<ULong64_t>, ROOT::RVec<Int_t>>(
            df1, triggerobject_filterbit + "_v15",
            "ROOT::VecOps::RVec<ULong64_t>", triggerobject_filterbit);

    auto trigger_matching = [pt_threshold_1, pt_threshold_2, eta_threshold_1,
                             eta_threshold_2, trigger_particle_id_value_1,
                             trigger_particle_id_value_2, trigger_bit_values_1,
                             trigger_bit_values_2, deltaR_threshold](
                                bool hlt_path_match,
                                const ROOT::Math::PtEtaPhiMVector &particle_1,
                                const ROOT::Math::PtEtaPhiMVector &particle_2,
                                ROOT::RVec<float> triggerobject_pts,
                                ROOT::RVec<float> triggerobject_etas,
                                ROOT::RVec<float> triggerobject_phis,
                                ROOT::RVec<UShort_t> triggerobject_ids_v12,
                                ROOT::RVec<ULong64_t>
                                    triggerobject_filterbits_v15) {
        auto triggerobject_ids =
            static_cast<ROOT::RVec<int>>(triggerobject_ids_v12);
        auto triggerobject_filterbits =
            static_cast<ROOT::RVec<int>>(triggerobject_filterbits_v15);

        bool match_result_p1 = false;
        bool match_result_p2 = false;
        if (hlt_path_match) {
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("Checking triggerobject match with particle ....");
            Logger::get("trigger::DoubleObjectFlag")->debug("First particle");
            match_result_p1 = matchParticle(
                particle_1, triggerobject_pts, triggerobject_etas,
                triggerobject_phis, triggerobject_ids, triggerobject_filterbits,
                pt_threshold_1, eta_threshold_1, trigger_particle_id_value_1,
                trigger_bit_values_1, deltaR_threshold);
            Logger::get("trigger::DoubleObjectFlag")->debug("Second particle");
            match_result_p2 = matchParticle(
                particle_2, triggerobject_pts, triggerobject_etas,
                triggerobject_phis, triggerobject_ids, triggerobject_filterbits,
                pt_threshold_2, eta_threshold_2, trigger_particle_id_value_2,
                trigger_bit_values_2, deltaR_threshold);
        }

        bool result = hlt_path_match & match_result_p1 & match_result_p2;
        Logger::get("trigger::SingleObjectFlag")
            ->debug("---> HLT Matching: {}", hlt_path_match);
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("---> First Object Matching: {}", match_result_p1);
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("---> Second Object Matching: {}", match_result_p2);
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("--->>>> result: {}", result);
        return result;
    };
    auto available_trigger = df.GetColumnNames();
    std::vector<std::string> matched_trigger_names;
    std::regex hlt_path_regex = std::regex(hlt_path);
    // loop over all available trigger names and check if the HLT path is
    // matching any of them
    for (auto &trigger : available_trigger) {
        if (std::regex_match(trigger, hlt_path_regex)) {
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("Found matching trigger: {}", trigger);
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("For HLT path: {}", hlt_path);
            matched_trigger_names.push_back(trigger);
        }
    }
    // if no matching trigger was found return the initial dataframe
    if (matched_trigger_names.size() == 0) {
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("No matching trigger for {} found, returning false for "
                    "trigger flag {}",
                    hlt_path, outputname);
        auto df3 = df2.Define(outputname, []() { return false; });
        return df3;
    } else if (matched_trigger_names.size() > 1) {
        Logger::get("trigger::DoubleObjectFlag")
            ->debug(
                "More than one matching trigger found, not implemented yet");
        throw std::invalid_argument(
            "received too many matching trigger paths, not implemented yet");
    } else {
        auto df3 = df2.Define(outputname, trigger_matching,
                              {matched_trigger_names[0], particle_1, particle_2,
                               triggerobject_pt, triggerobject_eta,
                               triggerobject_phi, triggerobject_id_column,
                               triggerobject_filterbit_column});
        return df3;
    }
}

/**
 * @brief This function generates a trigger flag based on the trigger object
 * matching for the selected objects. This relies on the
 * `trigger::matchParticle` function which does the object to trigger object
 * matching test.
 *
 * @note This function is defined for double object triggers only. For single
 * object triggers be referred to the `trigger::SingleObjectFlag` functions.
 *
 * @warning This function can be considered deprecated and will be removed
 * in the future. Please use the `trigger::experimental::ObjectFlag` function
 * instead.
 *
 * @param df input dataframe
 * @param outputname name of the output flag
 * @param particle_1 name of the column containing the Lorentz vector of the
 * first object/particle that should be matched to a trigger object
 * @param particle_2 name of the column containing the Lorentz vector of the
 * second object/particle that should be matched to a trigger object
 * @param triggerobject_pt name of the column containing the trigger object
 * \f$p_T\f$ values
 * @param triggerobject_eta name of the column containing the trigger object
 * \f$\eta\f$ values
 * @param triggerobject_phi name of the column containing the trigger object
 * \f$\phi\f$ values
 * @param triggerobject_id name of the column containing the trigger object
 * IDs
 * @param triggerobject_filterbit name of the column containing the trigger
 * object filter bits. Depending on the trigger object ID (e.g. electron,
 * muon, ...), this bitmap has a different meaning.
 * @param pt_threshold_1 \f$p_T\f$ threshold value the first tested object
 * has to exceed in order to be considered a match
 * @param pt_threshold_2 \f$p_T\f$ threshold value the second tested object
 * has to exceed in order to be considered a match
 * @param eta_threshold_1 \f$\eta\f$ threshold value the first tested object
 * has to be below in order to be considered a match
 * @param eta_threshold_2 \f$\eta\f$ threshold value the second tested object
 * has to be below in order to be considered a match
 * @param trigger_particle_id_value_1 trigger object ID value that should be
 * tested for the first object
 * @param trigger_particle_id_value_2 trigger object ID value that should be
 * tested for the second object
 * @param trigger_bit_values_1 list of trigger object filter bit positions that
 * should be tested for the first object. If no bit matching is desired, set
 * this value to -1 or an empty vector.
 * @param trigger_bit_values_2 list of trigger object filter bit positions that
 * should be tested for the second object. If no bit matching is desired, set
 * this value to -1 or an empty vector.
 * @param deltaR_threshold maximum \f$\Delta R\f$ value between the trigger
 * object and the tested object in order to be considered a match
 *
 * @return a new dataframe containing the trigger flag column
 *
 * @note this function is used for embedding samples
 */
ROOT::RDF::RNode DoubleObjectFlag(
    ROOT::RDF::RNode df, const std::string &outputname,
    const std::string &particle_1, const std::string &particle_2,
    const std::string &triggerobject_pt, const std::string &triggerobject_eta,
    const std::string &triggerobject_phi, const std::string &triggerobject_id,
    const std::string &triggerobject_filterbit, const float &pt_threshold_1,
    const float &pt_threshold_2, const float &eta_threshold_1,
    const float &eta_threshold_2, const int &trigger_particle_id_value_1,
    const int &trigger_particle_id_value_2,
    const std::vector<int> &trigger_bit_values_1,
    const std::vector<int> &trigger_bit_values_2,
    const float &deltaR_threshold) {
    // In nanoAODv12 the type of trigger object ID was changed to UShort_t
    // For v9 compatibility a type casting is applied
    auto [df1, triggerobject_id_column] =
        utility::Cast<ROOT::RVec<UShort_t>, ROOT::RVec<Int_t>>(
            df, triggerobject_id + "_v12", "ROOT::VecOps::RVec<UShort_t>",
            triggerobject_id);
    // In nanoAODv15 the type of trigger object ID was changed to ULong64_t
    // For v9 and v12 compatibility a type casting is applied
    auto [df2, triggerobject_filterbit_column] =
        utility::Cast<ROOT::RVec<ULong64_t>, ROOT::RVec<Int_t>>(
            df1, triggerobject_filterbit + "_v15",
            "ROOT::VecOps::RVec<ULong64_t>", triggerobject_filterbit);

    auto trigger_matching =
        [pt_threshold_1, pt_threshold_2, eta_threshold_1, eta_threshold_2,
         trigger_particle_id_value_1, trigger_particle_id_value_2,
         trigger_bit_values_1, trigger_bit_values_2,
         deltaR_threshold](const ROOT::Math::PtEtaPhiMVector &particle_1,
                           const ROOT::Math::PtEtaPhiMVector &particle_2,
                           ROOT::RVec<float> triggerobject_pts,
                           ROOT::RVec<float> triggerobject_etas,
                           ROOT::RVec<float> triggerobject_phis,
                           ROOT::RVec<UShort_t> triggerobject_ids_v12,
                           ROOT::RVec<ULong64_t> triggerobject_filterbits_v15) {
            auto triggerobject_ids =
                static_cast<ROOT::RVec<int>>(triggerobject_ids_v12);
            auto triggerobject_filterbits =
                static_cast<ROOT::RVec<int>>(triggerobject_filterbits_v15);
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("Checking triggerobject match with particle ....");
            Logger::get("trigger::DoubleObjectFlag")->debug("First particle");
            bool match_result_p1 = matchParticle(
                particle_1, triggerobject_pts, triggerobject_etas,
                triggerobject_phis, triggerobject_ids, triggerobject_filterbits,
                pt_threshold_1, eta_threshold_1, trigger_particle_id_value_1,
                trigger_bit_values_1, deltaR_threshold);
            Logger::get("trigger::DoubleObjectFlag")->debug("Second particle");
            bool match_result_p2 = matchParticle(
                particle_2, triggerobject_pts, triggerobject_etas,
                triggerobject_phis, triggerobject_ids, triggerobject_filterbits,
                pt_threshold_2, eta_threshold_2, trigger_particle_id_value_2,
                trigger_bit_values_2, deltaR_threshold);
            bool result = match_result_p1 & match_result_p2;
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("---> Matching p1: {}", match_result_p1);
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("---> Matching p2: {}", match_result_p2);
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("--->>>> result: {}", result);
            return result;
        };

    auto df3 =
        df2.Define(outputname, trigger_matching,
                   {particle_1, particle_2, triggerobject_pt, triggerobject_eta,
                    triggerobject_phi, triggerobject_id_column,
                    triggerobject_filterbit_column});
    return df3;
}

/**
 * @brief This function generates a trigger flag based on the trigger object
 * matching for the selected objects. This relies on the
 * `trigger::matchParticle` function which does the object to trigger object
 * matching test.
 *
 * @note This function is defined for double object triggers only. For single
 * object triggers be referred to the `trigger::SingleObjectFlag` functions.
 *
 * @warning This function can be considered deprecated and will be removed
 * in the future. Please use the `trigger::experimental::ObjectFlag` function
 * instead.
 *
 * @param df input dataframe
 * @param outputname name of the output flag
 * @param particle_1 name of the column containing the Lorentz vector of the
 * first object/particle that should be matched to a trigger object
 * @param particle_2 name of the column containing the Lorentz vector of the
 * second object/particle that should be matched to a trigger object
 * @param triggerobject_pt name of the column containing the trigger object
 * \f$p_T\f$ values
 * @param triggerobject_eta name of the column containing the trigger object
 * \f$\eta\f$ values
 * @param triggerobject_phi name of the column containing the trigger object
 * \f$\phi\f$ values
 * @param triggerobject_id name of the column containing the trigger object
 * IDs
 * @param triggerobject_filterbit name of the column containing the trigger
 * object filter bits. Depending on the trigger object ID (e.g. electron,
 * muon, ...), this bitmap has a different meaning.
 * @param triggerobject_l1pt name of the column containing the \f$p_T\f$ of the
 * level-1 trigger seed
 * @param hlt_path name of the column containing the HLT path to be checked,
 * this can be a valid regex.
 * @param pt_threshold_1 \f$p_T\f$ threshold value the first tested object
 * has to exceed in order to be considered a match
 * @param pt_threshold_2 \f$p_T\f$ threshold value the second tested object
 * has to exceed in order to be considered a match
 * @param eta_threshold_1 \f$\eta\f$ threshold value the first tested object
 * has to be below in order to be considered a match
 * @param eta_threshold_2 \f$\eta\f$ threshold value the second tested object
 * has to be below in order to be considered a match
 * @param trigger_particle_id_value_1 trigger object ID value that should be
 * tested for the first object
 * @param trigger_particle_id_value_2 trigger object ID value that should be
 * tested for the second object
 * @param l1pt_threshold_1 minimal \f$p_T\f$ of the level-1 seed matched to the
 * first tested object, negative values disable the requirement
 * @param l1pt_threshold_2 minimal \f$p_T\f$ of the level-1 seed matched to the
 * second tested object, negative values disable the requirement
 * @param trigger_bit_values_1 list of trigger object filter bit positions that
 * should be tested for the first object. If no bit matching is desired, set
 * this value to -1 or an empty vector.
 * @param trigger_bit_values_2 list of trigger object filter bit positions that
 * should be tested for the second object. If no bit matching is desired, set
 * this value to -1 or an empty vector.
 * @param deltaR_threshold maximum \f$\Delta R\f$ value between the trigger
 * object and the tested object in order to be considered a match
 *
 * @return a new dataframe containing the trigger flag column
 *
 * @note this function is used for embedding samples
 */
ROOT::RDF::RNode DoubleObjectFlag(
    ROOT::RDF::RNode df, const std::string &outputname,
    const std::string &particle_1, const std::string &particle_2,
    const std::string &triggerobject_pt, const std::string &triggerobject_eta,
    const std::string &triggerobject_phi, const std::string &triggerobject_id,
    const std::string &triggerobject_filterbit,
    const std::string &triggerobject_l1pt, const std::string &hlt_path,
    const float &pt_threshold_1, const float &pt_threshold_2,
    const float &eta_threshold_1, const float &eta_threshold_2,
    const int &trigger_particle_id_value_1,
    const int &trigger_particle_id_value_2,
    const std::vector<int> &trigger_bit_values_1,
    const std::vector<int> &trigger_bit_values_2, const float &l1pt_threshold_1,
    const float &l1pt_threshold_2, const float &deltaR_threshold) {
    // In nanoAODv12 the type of trigger object ID was changed to UShort_t
    // For v9 compatibility a type casting is applied
    auto [df1, triggerobject_id_column] =
        utility::Cast<ROOT::RVec<UShort_t>, ROOT::RVec<Int_t>>(
            df, triggerobject_id + "_v12", "ROOT::VecOps::RVec<UShort_t>",
            triggerobject_id);
    // In nanoAODv15 the type of trigger object ID was changed to ULong64_t
    // For v9 and v12 compatibility a type casting is applied
    auto [df2, triggerobject_filterbit_column] =
        utility::Cast<ROOT::RVec<ULong64_t>, ROOT::RVec<Int_t>>(
            df1, triggerobject_filterbit + "_v15",
            "ROOT::VecOps::RVec<ULong64_t>", triggerobject_filterbit);

    auto trigger_matching = [pt_threshold_1, pt_threshold_2, eta_threshold_1,
                             eta_threshold_2, trigger_particle_id_value_1,
                             trigger_particle_id_value_2, trigger_bit_values_1,
                             trigger_bit_values_2, l1pt_threshold_1,
                             l1pt_threshold_2, deltaR_threshold](
                                bool hlt_path_match,
                                const ROOT::Math::PtEtaPhiMVector &particle_1,
                                const ROOT::Math::PtEtaPhiMVector &particle_2,
                                ROOT::RVec<float> triggerobject_pts,
                                ROOT::RVec<float> triggerobject_etas,
                                ROOT::RVec<float> triggerobject_phis,
                                ROOT::RVec<UShort_t> triggerobject_ids_v12,
                                ROOT::RVec<ULong64_t>
                                    triggerobject_filterbits_v15,
                                ROOT::RVec<float> triggerobject_l1pts) {
        auto triggerobject_ids =
            static_cast<ROOT::RVec<int>>(triggerobject_ids_v12);
        auto triggerobject_filterbits =
            static_cast<ROOT::RVec<int>>(triggerobject_filterbits_v15);

        bool match_result_p1 = false;
        bool match_result_p2 = false;
        if (hlt_path_match) {
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("Checking triggerobject match with particle ....");
            Logger::get("trigger::DoubleObjectFlag")->debug("First particle");
            match_result_p1 = matchParticle(
                particle_1, triggerobject_pts, triggerobject_etas,
                triggerobject_phis, triggerobject_ids, triggerobject_filterbits,
                triggerobject_l1pts, pt_threshold_1, eta_threshold_1,
                trigger_particle_id_value_1, trigger_bit_values_1,
                l1pt_threshold_1, deltaR_threshold);
            Logger::get("trigger::DoubleObjectFlag")->debug("Second particle");
            match_result_p2 = matchParticle(
                particle_2, triggerobject_pts, triggerobject_etas,
                triggerobject_phis, triggerobject_ids, triggerobject_filterbits,
                triggerobject_l1pts, pt_threshold_2, eta_threshold_2,
                trigger_particle_id_value_2, trigger_bit_values_2,
                l1pt_threshold_2, deltaR_threshold);
        }

        bool result = hlt_path_match & match_result_p1 & match_result_p2;
        Logger::get("trigger::SingleObjectFlag")
            ->debug("---> HLT Matching: {}", hlt_path_match);
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("---> First Object Matching: {}", match_result_p1);
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("---> Second Object Matching: {}", match_result_p2);
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("--->>>> result: {}", result);
        return result;
    };
    auto available_trigger = df.GetColumnNames();
    std::vector<std::string> matched_trigger_names;
    std::regex hlt_path_regex = std::regex(hlt_path);
    // loop over all available trigger names and check if the HLT path is
    // matching any of them
    for (auto &trigger : available_trigger) {
        if (std::regex_match(trigger, hlt_path_regex)) {
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("Found matching trigger: {}", trigger);
            Logger::get("trigger::DoubleObjectFlag")
                ->debug("For HLT path: {}", hlt_path);
            matched_trigger_names.push_back(trigger);
        }
    }
    // if no matching trigger was found return the initial dataframe
    if (matched_trigger_names.size() == 0) {
        Logger::get("trigger::DoubleObjectFlag")
            ->debug("No matching trigger for {} found, returning false for "
                    "trigger flag {}",
                    hlt_path, outputname);
        auto df3 = df2.Define(outputname, []() { return false; });
        return df3;
    } else if (matched_trigger_names.size() > 1) {
        Logger::get("trigger::DoubleObjectFlag")
            ->debug(
                "More than one matching trigger found, not implemented yet");
        throw std::invalid_argument(
            "received too many matching trigger paths, not implemented yet");
    } else {
        auto df3 = df2.Define(
            outputname, trigger_matching,
            {matched_trigger_names[0], particle_1, particle_2, triggerobject_pt,
             triggerobject_eta, triggerobject_phi, triggerobject_id_column,
             triggerobject_filterbit_column, triggerobject_l1pt});
        return df3;
    }
}

/**
 * @brief This function generates a new column containing the prescale value
 * for a trigger given run and lumiblock. It is read from an external JSON file
 * containing prescale values for a specific trigger.
 *
 * @note The JSON files can be produced with the `brilcalc` tool from LUM POG
 * which needs to be run on lxplus. More details can be found here in the
 * [documentation](https://cms-service-lumi.web.cern.ch/cms-service-lumi/brilwsdoc.html#brilcalctrg)
 * of `brilcalc`.
 *
 * @param df input dataframe
 * @param correction_manager correction manager responsible for loading
 * the prescale trigger values
 * @param outputname name of the output column containing the prescale value
 * @param hlt_path name of the column containing the HLT path
 * @param run name of the column containing the run number
 * @param lumiblock name of the column containing the event lumiblock
 * @param prescale_file relative path to the JSON containing the prescale values
 *
 * @return a new dataframe containing the prescale value column
 */
ROOT::RDF::RNode
GetPrescaleValues(ROOT::RDF::RNode df,
                  correctionManager::CorrectionManager &correction_manager,
                  const std::string &outputname, const std::string &hlt_path,
                  const std::string &run, const std::string &lumiblock,
                  const std::string &prescale_file) {

    Logger::get("trigger::GetPrescaleValues")
        ->debug("reading json from {}", prescale_file);
    const nlohmann::json prescale_json =
        *correction_manager.loadjson(prescale_file);

    auto get_prescale = [prescale_json](const Bool_t hlt, const UInt_t run,
                                        const UInt_t lumiblock) {
        int prescale = -1;
        Logger::get("trigger::GetPrescaleValues")
            ->debug("run: {}, lumiblock: {}", run, lumiblock);

        if (hlt == false) {
            prescale = -2;
            Logger::get("trigger::GetPrescaleValues")
                ->debug("no HLT hit, prescale value: {}", prescale);
            return prescale;
        }

        const std::string s_run = std::to_string(run);
        if (prescale_json.find(s_run) != prescale_json.end()) {
            Logger::get("trigger::GetPrescaleValues")
                ->debug("found run in JSON ...");

            unsigned highest_lumi = 1;
            for (auto &[i_key, i_value] : prescale_json[s_run].items()) {
                Logger::get("trigger::GetPrescaleValues")
                    ->debug("... checking lumi {}, prescale {} ...",
                            std::stoi(i_key), int(i_value));
                if (lumiblock >= std::stoi(i_key)) {
                    if (std::stoi(i_key) >= highest_lumi) {
                        highest_lumi = std::stoi(i_key);
                        prescale = i_value;
                        Logger::get("trigger::GetPrescaleValues")
                            ->debug("... assigning prescale value: {}",
                                    prescale);
                    }
                }
            }
        } else {
            prescale = -3;
            Logger::get("trigger::GetPrescaleValues")
                ->debug(
                    "could not find run and lumi in JSON, prescale value: {}",
                    prescale);
        }
        return prescale;
    };
    auto df1 = df.Define(outputname, get_prescale, {hlt_path, run, lumiblock});
    return df1;
}

/**
 * @brief If a trigger flag passed, the product of one group of scale factors
 * is used, otherwise the product of another group.
 *
 * Examples: for a single lepton or lepton+tau cross trigger,
 * `sf_inputs = {sf_single, sf_lepton, sf_tau}` with `n_pass_sfs = 1`; for the
 * DiTau or DiTau+Jet trigger,
 * `sf_inputs = {sf_ditau_1, sf_ditau_2, sf_ditaujet_1, sf_ditaujet_2, sf_jet}`
 * with `n_pass_sfs = 2`.
 *
 * @note The selection is built as a JIT expression, so the scale factor
 * columns may have different types (float, double). The product is evaluated
 * in the column types and converted to double afterwards.
 *
 * @param df input dataframe
 * @param outputname name of the output column containing the scale factor
 * @param pass_flag name of the (bool) column containing the trigger flag
 * @param sf_inputs names of the scale factor columns: first the ones used if
 * the flag passed, followed by the ones used otherwise
 * @param n_pass_sfs number of leading entries of `sf_inputs` that are used if
 * the flag passed
 *
 * @return a new dataframe containing the new column
 */
ROOT::RDF::RNode SelectScaleFactor(ROOT::RDF::RNode df,
                                   const std::string &outputname,
                                   const std::string &pass_flag,
                                   const std::vector<std::string> &sf_inputs,
                                   const int &n_pass_sfs) {
    if (n_pass_sfs < 1 || static_cast<size_t>(n_pass_sfs) >= sf_inputs.size()) {
        throw std::invalid_argument("trigger::SelectScaleFactor: need at least "
                                    "one scale factor for both the "
                                    "passing and the failing case");
    }
    auto product = [&](size_t begin, size_t end) {
        std::string expression;
        for (size_t i = begin; i < end; ++i) {
            expression += (i > begin ? " * " : "") + sf_inputs[i];
        }
        return expression;
    };
    const std::string expression = "static_cast<double>(" + pass_flag + " ? (" +
                                   product(0, n_pass_sfs) + ") : (" +
                                   product(n_pass_sfs, sf_inputs.size()) + "))";
    return df.Define(outputname, expression);
}
} // end namespace trigger
