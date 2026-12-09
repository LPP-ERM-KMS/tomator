import numpy as np

from .rates import ReactionRates
from .collisions import (
    ndamp,
    safe_rate,
    CM3_TO_M3,
    M3_TO_CM3,
)

# ============================================================
# Diagnostic quantities for TOMATOR
#
# IMPORTANT
# ---------
# This module is a post-processing / diagnostic module only.
# It does NOT modify the plasma state and does NOT feed any
# source term back into the TOMATOR time evolution.
#
# The purpose of this module is to reconstruct selected
# electron-impact reaction rates and selected electron-neutral
# H/H2 energy-loss channels using the same reaction-rate
# functions and source-term convention as collisions.py.
#
# In particular:
#
#   1. Sion_* quantities describe electron production rates
#      associated with selected electron-impact ionization
#      reactions.
#
#   2. Pen_* quantities describe selected electron-neutral
#      H/H2 energy-loss channels reconstructed consistently
#      with the collision-source convention used by the
#      main TOMATOR Python solver.
#
#   3. Pen_total is ONLY the sum of the selected excitation,
#      dissociation, ionization, and e-H2 elastic channels
#      included below. It must NOT be interpreted as the sum
#      of every collisional or transport energy-loss process
#      contained in the complete TOMATOR solver.
#
# Units used in this module:
#
#   density             : m^-3
#   temperature         : eV
#   reaction coefficient: m^3 s^-1 after conversion
#   reaction rate       : m^-3 s^-1
#   Pen_*               : W m^-3
#
# ============================================================


rates = ReactionRates()

# Exact conversion:
#
#   1 eV = 1.602176634e-19 J
#
# Used below to convert the TOMATOR energy-source quantities
# from eV m^-3 s^-1 to J m^-3 s^-1 = W m^-3.
EV_TO_J = 1.602176634e-19


def compute_diagnostics(
    ne,
    Te,
    nH,
    TH,
    nHi,
    THi,
    nH2,
    TH2,
    nH2i,
    TH2i,
    nH3i,
    TH3i,
    reaction_flags=None,
    nHeI=None, nHeII=None, nHeIII=None,
):
    """
    Compute additional diagnostic quantities without modifying
    the plasma state.

    Parameters
    ----------
    ne : array_like
        Electron density [m^-3].

    Te : array_like
        Electron temperature [eV].

    nH : array_like
        Atomic hydrogen density [m^-3].

    TH : array_like
        Atomic hydrogen temperature [eV].

    nHi : array_like
        H+ ion density [m^-3].

    THi : array_like
        H+ ion temperature [eV].

    nH2 : array_like
        Molecular hydrogen H2 density [m^-3].

    TH2 : array_like
        Molecular hydrogen H2 temperature [eV].

    nH2i : array_like
        H2+ ion density [m^-3].

    TH2i : array_like
        H2+ ion temperature [eV].

    nH3i : array_like
        H3+ ion density [m^-3].

    TH3i : array_like
        H3+ ion temperature [eV].

    Returns
    -------
    dict of numpy arrays

        Sion_H
            Electron production rate from atomic-H ionization
            [m^-3 s^-1].

        Sion_H2
            Electron production rate from direct H2 ionization
            [m^-3 s^-1].

        Sion_H2_dis
            Electron production rate from H2 dissociative
            ionization [m^-3 s^-1].

        Sion_e_total
            Sum of the three electron-impact ionization sources
            listed above [m^-3 s^-1].

        Pen_exc
            Selected electron-neutral excitation energy-loss
            power density [W m^-3].

        Pen_diss
            H2 dissociation energy-loss power density
            [W m^-3].

        Pen_ion
            Selected electron-impact ionization energy-loss
            power density [W m^-3].

        Pen_elas
            e-H2 elastic energy-transfer power density
            [W m^-3].

        Pen_total
            Sum of Pen_exc, Pen_diss, Pen_ion, and Pen_elas
            [W m^-3].

            IMPORTANT:
            This is the total of the SELECTED electron-neutral
            H/H2 channels included in this diagnostic routine.
            It is not the total of all collisional, Coulomb,
            recombination, charge-exchange, transport, or other
            energy-transfer processes in the complete solver.

        fion_H
            Local fraction of hydrogen nuclei contained in
            ionized hydrogen species [-].
    """

    # ============================================================
    # 0. Unit conversion for reaction-rate routines
    # ============================================================
    #
    # TOMATOR reaction-rate routines use a mixture of SI and
    # cgs conventions internally. In particular, some rate
    # routines and the neutral-density damping function ndamp()
    # require densities in cm^-3.
    #
    # Convert:
    #
    #     m^-3 -> cm^-3
    #
    # before calling those routines.
    #
    # These converted densities are used only for evaluating
    # rate coefficients / damping factors. Reaction rates below
    # are evaluated using the original SI densities.
    # ============================================================

    ne_cgs = ne * M3_TO_CM3
    nH_cgs = nH * M3_TO_CM3
    nH2_cgs = nH2 * M3_TO_CM3


    # ============================================================
    # 1. Electron-impact ionization sources
    # ============================================================
    #
    # For a two-body electron-impact reaction:
    #
    #     e + X -> products
    #
    # the volumetric reaction rate is
    #
    #     S = k * ne * nX
    #
    # where
    #
    #     k  : reaction-rate coefficient [m^3 s^-1]
    #     ne : electron density [m^-3]
    #     nX : target-species density [m^-3]
    #
    # Therefore:
    #
    #     S [m^-3 s^-1]
    #
    # The three channels below are used to quantify the
    # electron-impact ionization source in the H/H2 plasma.
    # ============================================================


    # ------------------------------------------------------------
    # 1.1 Atomic hydrogen ionization
    #
    #     e + H -> 2e + H+
    #
    # One additional free electron is produced per reaction.
    # ------------------------------------------------------------

    k_H_ion = (
        rates.H_ionization(Te)
        * ndamp(nH_cgs)
        * CM3_TO_M3
    )

    Sion_H = safe_rate(
        k_H_ion,
        ne,
        nH
    )


    # ------------------------------------------------------------
    # 1.2 Direct molecular-hydrogen ionization
    #
    #     e + H2 -> 2e + H2+
    #
    # One additional free electron is produced per reaction.
    # ------------------------------------------------------------

    k_H2_ion = (
        rates.H2_ionization(
            Te,
            ne_cgs
        )
        * ndamp(nH2_cgs)
        * CM3_TO_M3
    )

    Sion_H2 = safe_rate(
        k_H2_ion,
        ne,
        nH2
    )


    # ------------------------------------------------------------
    # 1.3 Dissociative ionization of H2
    #
    #     e + H2 -> 2e + H+ + H
    #
    # The molecule is ionized and dissociated in the same
    # electron-impact reaction.
    #
    # NOTE:
    # This quantity is NOT the ordinary H2 dissociation rate.
    # Ordinary dissociation
    #
    #     e + H2 -> e + H + H
    #
    # is calculated separately below as rate_H2_diss.
    # ------------------------------------------------------------

    k_H2_dision = (
        rates.H2i_dissociative_ionization(Te)
        * ndamp(nH2_cgs)
        * CM3_TO_M3
    )

    Sion_H2_dis = safe_rate(
        k_H2_dision,
        ne,
        nH2
    )


    # ------------------------------------------------------------
    # 1.4 Total selected electron-impact ionization source
    #
    # This quantity contains ONLY the three ionization channels
    # defined above:
    #
    #     atomic-H ionization
    #   + direct H2 ionization
    #   + H2 dissociative ionization
    #
    # It therefore represents the electron-impact ionization
    # source used for the present diagnostic analysis.
    # ------------------------------------------------------------

    Sion_e_total = (
        Sion_H
        + Sion_H2
        + Sion_H2_dis
    )


    # ============================================================
    # 2. Selected electron-neutral H/H2 energy-loss diagnostics
    # ============================================================
    #
    # IMPORTANT: TOMATOR ENERGY-SOURCE CONVENTION
    # ------------------------------------------------------------
    #
    # The collision terms below are first reconstructed using
    # the same convention as collisions.py.
    #
    # In collisions.py, the collision energy-source quantities
    # are expressed in the d(nT)/dt convention.
    #
    # The main TOMATOR solver evolves the thermal-energy variable
    #
    #     E = (3/2) * n * T .
    #
    # Therefore, before the collision energy-source terms enter
    # the energy equation, solver.py applies
    #
    #     ENERGY_FACTOR = 3/2 .
    #
    # To make the Pen_* diagnostics directly consistent with the
    # collision energy sources actually used by the main solver,
    # the same factor 3/2 is applied here.
    #
    # Thus the conversion used below is
    #
    #     Pen = Q * (3/2) * e
    #
    # where
    #
    #     Q   : collision energy-loss quantity in the
    #           collisions.py d(nT)/dt convention
    #
    #     e   : EV_TO_J = 1.602176634e-19 J/eV
    #
    # giving
    #
    #     Pen [W m^-3].
    #
    # The factor 3/2 is therefore NOT an additional reaction
    # threshold energy. It is the conversion required to keep
    # these diagnostic quantities consistent with the thermal-
    # energy variable E = (3/2)nT used by the Python solver.
    #
    # The diagnostic decomposition below includes selected
    # electron-neutral H/H2 processes:
    #
    #     excitation
    #     dissociation
    #     ionization
    #     e-H2 elastic energy transfer
    #
    # It does NOT contain every collision or energy-transfer
    # process available in the complete TOMATOR collision model.
    # ============================================================


    # ------------------------------------------------------------
    # 2.1 Atomic-H electronic excitation
    #
    #     e + H -> e + H*
    #
    # Energy coefficient used consistently with collisions.py:
    #
    #     10.2 eV
    #
    # Q_H_exc is kept in the collision-source convention here.
    # The conversion to W/m^3 is performed later together with
    # all other selected energy-loss channels.
    # ------------------------------------------------------------

    k_H_exc = (
        rates.H_excitation(Te)
        * CM3_TO_M3
    )

    rate_H_exc = safe_rate(
        k_H_exc,
        ne,
        nH
    )

    Q_H_exc = (
        rate_H_exc
        * 10.2
    )


    # ------------------------------------------------------------
    # 2.2 Atomic-H ionization energy loss
    #
    # Uses the same atomic-H ionization reaction rate Sion_H
    # calculated above.
    #
    # Energy coefficient:
    #
    #     13.6 eV
    # ------------------------------------------------------------

    Q_H_ion = (
        Sion_H
        * 13.6
    )


    # ------------------------------------------------------------
    # 2.3 H2 vibrational excitation
    #
    # Two vibrational excitation channels are included here,
    # following the corresponding reaction-rate functions used
    # by collisions.py.
    #
    # The associated energy coefficients are:
    #
    #     channel a : 0.5 eV
    #     channel b : 1.0 eV
    #
    # The Te > 0.1 eV mask follows the treatment used for these
    # excitation channels in the collision model.
    # ------------------------------------------------------------

    mask_exc = Te > 0.1

    k_vib_a = (
        rates.H2_excitation_vib_a(Te)
        * CM3_TO_M3
    )

    rate_vib_a = safe_rate(
        k_vib_a,
        ne,
        nH2
    )

    rate_vib_a = np.where(
        mask_exc,
        rate_vib_a,
        0.0
    )

    k_vib_b = (
        rates.H2_excitation_vib_b(Te)
        * CM3_TO_M3
    )

    rate_vib_b = safe_rate(
        k_vib_b,
        ne,
        nH2
    )

    rate_vib_b = np.where(
        mask_exc,
        rate_vib_b,
        0.0
    )

    Q_H2_vib = (
        rate_vib_a * 0.5
        + rate_vib_b * 1.0
    )


    # ------------------------------------------------------------
    # 2.4 H2 electronic excitation
    #
    # Three electronic excitation channels are included:
    #
    #     B  state : 12.1 eV
    #     C  state : 12.4 eV
    #     EF state : 12.7 eV
    #
    # Their contributions are summed to form Q_H2_elec.
    # ------------------------------------------------------------

    k_B = (
        rates.H2_excitation_elec_B(Te)
        * CM3_TO_M3
    )

    k_C = (
        rates.H2_excitation_elec_C(Te)
        * CM3_TO_M3
    )

    k_EF = (
        rates.H2_excitation_elec_EF(Te)
        * CM3_TO_M3
    )

    rate_B = safe_rate(
        k_B,
        ne,
        nH2
    )

    rate_C = safe_rate(
        k_C,
        ne,
        nH2
    )

    rate_EF = safe_rate(
        k_EF,
        ne,
        nH2
    )

    Q_H2_elec = (
        rate_B * 12.1
        + rate_C * 12.4
        + rate_EF * 12.7
    )


    # ------------------------------------------------------------
    # 2.5 Ordinary H2 dissociation
    #
    #     e + H2 -> e + H + H
    #
    # IMPORTANT:
    # This is ordinary molecular dissociation and is different
    # from the dissociative-ionization source Sion_H2_dis.
    #
    # The rate coefficient depends on both Te and ne in the
    # reaction-rate routine.
    #
    # Energy coefficient used consistently with collisions.py:
    #
    #     10.5 eV
    # ------------------------------------------------------------

    k_H2_diss = (
        rates.H2_dissociation(
            Te,
            ne_cgs
        )
        * ndamp(nH2_cgs)
        * CM3_TO_M3
    )

    rate_H2_diss = safe_rate(
        k_H2_diss,
        ne,
        nH2
    )

    Q_H2_diss = (
        rate_H2_diss
        * 10.5
    )


    # ------------------------------------------------------------
    # 2.6 Direct H2 ionization energy loss
    #
    #     e + H2 -> 2e + H2+
    #
    # Uses the previously calculated Sion_H2.
    #
    # Energy coefficient:
    #
    #     15.4 eV
    # ------------------------------------------------------------

    Q_H2_ion = (
        Sion_H2
        * 15.4
    )


    # ------------------------------------------------------------
    # 2.7 H2 dissociative-ionization energy loss
    #
    #     e + H2 -> 2e + H+ + H
    #
    # Uses the previously calculated Sion_H2_dis.
    #
    # Energy coefficient:
    #
    #     18.0 eV
    # ------------------------------------------------------------

    Q_H2_dision = (
        Sion_H2_dis
        * 18.0
    )


    # ------------------------------------------------------------
    # 2.8 Electron-H2 elastic energy transfer
    #
    # Elastic collisions transfer thermal energy between the
    # electron and H2 populations without ionization,
    # excitation, or dissociation.
    #
    # The energy-transfer factor is
    #
    #              4 * me/mH2
    #     L = -----------------------
    #         (1 + me/mH2)^2
    #
    # with
    #
    #     me/mH2 = 1/3672.
    #
    # The sign convention used here is:
    #
    #     Q_H2_elas > 0
    #
    # means net electron energy loss.
    #
    # Therefore, for Te > TH2, energy is transferred from
    # electrons to H2 and Q_H2_elas is positive.
    # ------------------------------------------------------------

    me_over_mH2 = 1.0 / 3672.0

    L_eH2 = (
        4.0 * me_over_mH2
        / (1.0 + me_over_mH2)**2
    )

    k_eH2_elas = (
        rates.H2_elastic(Te)
        * CM3_TO_M3
    )

    rate_eH2_elas = safe_rate(
        k_eH2_elas,
        ne,
        nH2
    )

    Q_H2_elas = (
        rate_eH2_elas
        * L_eH2
        * (Te - TH2)
    )


    # ============================================================
    # 2.9 Group selected electron-neutral energy-loss channels
    # ============================================================
    #
    # Excitation:
    #
    #     atomic-H electronic excitation
    #   + H2 vibrational excitation
    #   + H2 electronic excitation
    #
    # Dissociation:
    #
    #     ordinary H2 dissociation
    #
    # Ionization:
    #
    #     atomic-H ionization
    #   + direct H2 ionization
    #   + H2 dissociative ionization
    #
    # Elastic:
    #
    #     e-H2 elastic energy transfer
    #
    # Q_en_total is ONLY the sum of these selected
    # electron-neutral H/H2 channels.
    # ============================================================

    Q_exc = (
        Q_H_exc
        + Q_H2_vib
        + Q_H2_elec
    )

    Q_diss = (
        Q_H2_diss
    )

    Q_ion = (
        Q_H_ion
        + Q_H2_ion
        + Q_H2_dision
    )

    Q_elas = (
        Q_H2_elas
    )

    Q_en_total = (
        Q_exc
        + Q_diss
        + Q_ion
        + Q_elas
    )


    # ============================================================
    # 2.10 Convert selected TOMATOR collision energy-loss terms
    #      to power density [W m^-3]
    # ============================================================
    #
    # collisions.py constructs these terms using the d(nT)/dt
    # convention, whereas the main solver evolves
    #
    #     E = (3/2) * n * T.
    #
    # Therefore the solver applies ENERGY_FACTOR = 3/2 to the
    # collision energy-source terms.
    #
    # The same conversion is reproduced here:
    #
    #     factor = (3/2) * (eV -> J)
    #
    # so that
    #
    #     Pen [W m^-3]
    #
    # is consistent with the energy-source convention used by
    # the main Python TOMATOR solver.
    #
    # IMPORTANT:
    # The factor 3/2 is associated with the solver's thermal-
    # energy convention. It must not be interpreted as changing
    # the individual reaction-energy coefficients listed above.
    # ============================================================

    factor = 1.5 * EV_TO_J

    Pen_exc = (
        Q_exc
        * factor
    )

    Pen_diss = (
        Q_diss
        * factor
    )

    Pen_ion = (
        Q_ion
        * factor
    )

    Pen_elas = (
        Q_elas
        * factor
    )

    Pen_total = (
        Q_en_total
        * factor
    )


    # ============================================================
    # 3. Local hydrogen-nuclei ionization fraction
    # ============================================================
    #
    # This diagnostic counts hydrogen nuclei rather than the
    # number of particles.
    #
    # Ionized hydrogen nuclei:
    #
    #     H+  contributes 1 ionized H nucleus
    #     H2+ contributes 2 ionized H nuclei
    #     H3+ contributes 3 ionized H nuclei
    #
    # Therefore:
    #
    #     N_H,ion = nH+
    #             + 2*nH2+
    #             + 3*nH3+
    #
    # Total hydrogen nuclei include neutral H, neutral H2,
    # H+, H2+, and H3+:
    #
    #     N_H,total = nH
    #               + 2*nH2
    #               + nH+
    #               + 2*nH2+
    #               + 3*nH3+
    #
    # and
    #
    #     fion_H = N_H,ion / N_H,total.
    #
    # Thus:
    #
    #     fion_H = 0 : hydrogen nuclei are neutral
    #     fion_H = 1 : all hydrogen nuclei are in ionized species
    #
    # The np.divide construction safely returns zero where the
    # total hydrogen-nuclei density is zero.
    # ============================================================

    nH_nuclei_ionized = (
        nHi
        + 2.0 * nH2i
        + 3.0 * nH3i
    )

    nH_nuclei_total = (
        nH
        + 2.0 * nH2
        + nHi
        + 2.0 * nH2i
        + 3.0 * nH3i
    )

    fion_H = np.divide(
        nH_nuclei_ionized,
        nH_nuclei_total,
        out=np.zeros_like(nH_nuclei_total),
        where=nH_nuclei_total > 0.0
    )


    # Additional ionization diagnostics: reproduce collision-source gates.
    flags = reaction_flags or {}
    if not flags.get('bH', True) or not flags.get('bH_ion', True) or not flags.get('bH2', True) or not flags.get('bH2_ion', True) or not flags.get('bH2_dision', True):
        raise ValueError('Selected electron-impact diagnostics require H/H2 ionization enabled; revise diagnostics for disabled channels')
    def enabled(group, flag):
        return bool(flags.get(group, True) and flags.get(flag, True))

    zeros = np.zeros_like(ne, dtype=float)
    Sion_HiH = zeros.copy()
    Sion_HiH2 = zeros.copy()
    Sion_HiHeI = zeros.copy()
    Sion_HeI = zeros.copy()
    Sion_HeII = zeros.copy()
    if enabled('bion', 'bion_HiH_ion'):
        k = rates.HiH_ionization(THi, TH) * ndamp(nH_cgs) * CM3_TO_M3
        Sion_HiH = safe_rate(k, nHi, nH)
    if enabled('bion', 'bion_HiH2_325') and flags.get('bH2', True):
        k = rates.HiH2_ionization(THi, TH2) * ndamp(nHi * M3_TO_CM3) * CM3_TO_M3
        Sion_HiH2 = safe_rate(k, nHi, nH2)
    if flags.get('bHe', False) and nHeI is not None:
        if flags.get('bHeI_ion', True):
            k = rates.HeI_ionization(Te, ne_cgs) * ndamp(nHeI * M3_TO_CM3) * CM3_TO_M3
            Sion_HeI = safe_rate(k, ne, nHeI)
        if flags.get('bHeII_ion', True) and nHeII is not None:
            k = rates.HeII_ionization(Te, ne_cgs) * ndamp(nHeII * M3_TO_CM3) * CM3_TO_M3
            Sion_HeII = safe_rate(k, ne, nHeII)
        if enabled('bion', 'bion_HiHeI_ion'):
            # THeI is needed only when helium ionization is enabled.
            THeI = flags.get('_THeI')
            if THeI is None:
                raise ValueError('Helium ionization enabled but _THeI is unavailable')
            k = rates.HiHeI_ionization(THi, THeI) * ndamp(nHi * M3_TO_CM3) * CM3_TO_M3
            Sion_HiHeI = safe_rate(k, nHi, nHeI)
    Sion_i_total = Sion_HiH + Sion_HiH2 + Sion_HiHeI
    Sion_e_He = Sion_HeI + Sion_HeII
    Sion_e_all = Sion_e_total + Sion_e_He
    Sion_all = Sion_e_all + Sion_i_total
    Sion_e_fraction = np.divide(Sion_e_all, Sion_all, out=zeros.copy(), where=Sion_all > 0)
    Sion_i_fraction = np.divide(Sion_i_total, Sion_all, out=zeros.copy(), where=Sion_all > 0)

    # ============================================================
    # 4. Return diagnostic arrays
    # ============================================================
    #
    # Ionization-source diagnostics:
    #
    #     Sion_H
    #     Sion_H2
    #     Sion_H2_dis
    #     Sion_e_total
    #
    # Selected electron-neutral energy-loss diagnostics:
    #
    #     Pen_exc
    #     Pen_diss
    #     Pen_ion
    #     Pen_elas
    #     Pen_total
    #
    # Ionization-state diagnostic:
    #
    #     fion_H
    #
    # NOTE:
    # Pen_total is the sum of the four selected Pen_* channels
    # above. It is NOT the complete total energy loss of the
    # TOMATOR plasma model.
    # ============================================================

    return {
        'Sion_H': Sion_H,
        'Sion_H2': Sion_H2,
        'Sion_H2_dis': Sion_H2_dis,
        'Sion_e_total': Sion_e_total,
        'Sion_HiH': Sion_HiH,
        'Sion_HiH2': Sion_HiH2,
        'Sion_HiHeI': Sion_HiHeI,
        'Sion_HeI': Sion_HeI,
        'Sion_HeII': Sion_HeII,
        'Sion_i_total': Sion_i_total,
        'Sion_e_all': Sion_e_all,
        'Sion_all': Sion_all,
        'Sion_e_fraction_local': Sion_e_fraction,
        'Sion_i_fraction_local': Sion_i_fraction,

        'Pen_exc': Pen_exc,
        'Pen_diss': Pen_diss,
        'Pen_ion': Pen_ion,
        'Pen_elas': Pen_elas,
        'Pen_total': Pen_total,

        'fion_H': fion_H,
    }