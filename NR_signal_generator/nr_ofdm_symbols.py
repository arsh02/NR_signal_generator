# 3GPP TS 38.211 Tables 4.3.2-1 and 4.3.2-2:
#   - Normal cyclic prefix: 14 OFDM symbols per slot (all supported numerologies)
#   - Extended cyclic prefix: 12 OFDM symbols per slot (numerology mu=2 only)
# 16 is an additional non-3GPP option for lab / test waveforms.

NR_SYMBOLS_PER_SLOT_OPTIONS = (12, 14, 16)


def validate_symbols_per_slot(n_symb_slot, mu):
    n_symb_slot = int(n_symb_slot)
    if n_symb_slot not in NR_SYMBOLS_PER_SLOT_OPTIONS:
        raise Exception(
            "symbols_per_slot must be one of {{{}}}: "
            "3GPP normal CP=14, extended CP=12 (mu=2 only), plus optional 16".format(
                ", ".join(str(x) for x in NR_SYMBOLS_PER_SLOT_OPTIONS)
            )
        )
    if n_symb_slot == 12 and int(mu) != 2:
        raise Exception(
            "12 OFDM symbols per slot (extended CP) is only defined for numerology mu=2 "
            "(3GPP TS 38.211 Table 4.3.2-2)"
        )
    return n_symb_slot


def bwp_symbols_per_slot(bwp, default=14):
    """OFDM symbols per slot for a bandwidth-part descriptor.

    BWP layout: [mu, total_ofdm_symbols, bw_low, bw_high, (optional) symbols_per_slot]
    When the fifth field is omitted, *default* is used (typically instance symbols_per_slot).
    """
    if len(bwp) >= 5 and bwp[4] is not None:
        n_symb_slot = int(bwp[4])
    else:
        n_symb_slot = int(default)
    return validate_symbols_per_slot(n_symb_slot, int(bwp[0]))


def validate_bwp_list(bwp_array, default_symbols_per_slot=14):
    """Validate every BWP entry in a multi-carrier configuration."""
    if not hasattr(bwp_array, "__len__"):
        return
    for carrier_bwps in bwp_array:
        if not hasattr(carrier_bwps, "__len__"):
            continue
        for bwp in carrier_bwps:
            if hasattr(bwp, "__len__") and len(bwp) >= 1:
                bwp_symbols_per_slot(bwp, default=default_symbols_per_slot)