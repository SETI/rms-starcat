################################################################################
# starcat/ucac4.py
################################################################################

"""Support for the UCAC4 star catalog.

UCAC4 holds about 113 million stars and is complete from the brightest stars to about
magnitude R=16. It is distributed as 900 binary zone files, each covering 0.2 degrees of
declination and sorted by increasing right ascension; only the zone files overlapping a
search are read.

Reference:
    Zacharias, N. et al. 2013, The Astronomical Journal, 145, 44
"""

from __future__ import annotations

import os
import struct
from collections.abc import Iterator
from pathlib import Path
from typing import Any, ClassVar, cast

import numpy as np
from filecache import FCPath

from .starcatalog import HALFPI, MAS_TO_RAD, YEAR_TO_SEC, Star, StarCatalog


class UCAC4Star(Star):
    """A holder for star attributes.

    This class includes attributes unique to the UCAC4 catalog."""

    UCAC4_OBJ_TYPE_CLEAN = 0
    UCAC4_OBJ_TYPE_NEAR_OVEREXPOSED = 1
    UCAC4_OBJ_TYPE_STREAK = 2
    UCAC4_OBJ_TYPE_HPM = 3
    UCAC4_OBJ_TYPE_EXT_HPM = 4
    UCAC4_OBJ_TYPE_POOR_PM = 5
    UCAC4_OBJ_TYPE_SUBST_ASTROMETRY = 6
    UCAC4_OBJ_TYPE_SUPPL = 7
    UCAC4_OBJ_TYPE_HPM_NOT_MATCHED = 8
    UCAC4_OBJ_TYPE_HPM_DISCREPANT = 9

    UCAC4_OBJ_TYPE_STRINGS: ClassVar[list[str]] = [
        'CLEAN', 'NEAR_OVEREXPOSED', 'STREAK', 'HPM',
        'EXT_HPM', 'POOR_PM', 'SUBST_ASTROMETRY', 'SUPPL',
        'HPM_NOT_MATCHED', 'HPM_DISCREPANT']

    #CATMATCH_TYCHO = 0
    #CATMATCH_AC2000 = 1
    #CATMATCH_AGK2_BONN = 2
    #CATMATCH_AGK2_HAMBURG = 3
    #CATMATCH_ZONE_ASTROGRAPH = 4
    #CATMATCH_BLACK_BIRCH = 5
    #CATMATCH_LICK_ASTROGRAPH = 6
    #CATMATCH_NPM_LICK = 7
    #CATMATCH_SPM_YSJ1 = 8

    UCAC4_DOUBLE_STAR_FLAG_SINGLE = 0
    UCAC4_DOUBLE_STAR_FLAG_COMP1 = 1
    UCAC4_DOUBLE_STAR_FLAG_COMP2 = 2
    UCAC4_DOUBLE_STAR_FLAG_BLENDED = 3

    UCAC4_DOUBLE_STAR_FLAG_STRINGS: ClassVar[list[str]] = [
        'SINGLE', 'COMP1', 'COMP2', 'BLENDED']

    UCAC4_DOUBLE_STAR_TYPE_NONE = 0
    UCAC4_DOUBLE_STAR_TYPE_1PEAK = 1
    UCAC4_DOUBLE_STAR_TYPE_2PEAK = 2
    UCAC4_DOUBLE_STAR_TYPE_SECONDARY_PEAK = 3
    UCAC4_DOUBLE_STAR_TYPE_1PEAK_FIT = 4
    UCAC4_DOUBLE_STAR_TYPE_2PEAK_FIT = 5
    UCAC4_DOUBLE_STAR_TYPE_SECONDARY_PEAK_FIT = 6

    UCAC4_DOUBLE_STAR_TYPE_STRINGS: ClassVar[list[str]] = [
        'NONE', '1PEAK', '2PEAK', 'SECONDARY_PEAK',
        '1PEAK_FIT', '2PEAK_FIT',
        'SECONDARY_PEAK_FIT']

    # 2MASS photometric quality (ph_qual); A through D are valid measurements
    UCAC4_2MASS_PH_QUAL_NONE = 0
    UCAC4_2MASS_PH_QUAL_X = 1
    UCAC4_2MASS_PH_QUAL_U = 2
    UCAC4_2MASS_PH_QUAL_F = 3
    UCAC4_2MASS_PH_QUAL_E = 4
    UCAC4_2MASS_PH_QUAL_A = 5
    UCAC4_2MASS_PH_QUAL_B = 6
    UCAC4_2MASS_PH_QUAL_C = 7
    UCAC4_2MASS_PH_QUAL_D = 8

    UCAC4_2MASS_PH_QUAL_STRINGS: ClassVar[list[str]] = [
        'NONE', 'X', 'U', 'F', 'E', 'A', 'B', 'C', 'D']

    # 2MASS contamination and confusion flag (cc_flg)
    UCAC4_2MASS_CC_FLAG_NONE = 0
    UCAC4_2MASS_CC_FLAG_PERSISTENCE = 1
    UCAC4_2MASS_CC_FLAG_CONFUSION = 2
    UCAC4_2MASS_CC_FLAG_DIFFRACTION = 3
    UCAC4_2MASS_CC_FLAG_STRIPE = 4
    UCAC4_2MASS_CC_FLAG_BANDMERGE = 5

    UCAC4_2MASS_CC_FLAG_STRINGS: ClassVar[list[str]] = [
        '0', 'p', 'c', 'd', 's', 'b']

    def __init__(self) -> None:
        """Constructor for UCAC4Star.

        See :class:`~starcat.Star` for the attributes common to all catalogs.
        """

        # Initialize the standard fields
        super().__init__()

        # Initialize the UCAC4-specific fields
        self.vmag_model: float | None = None
        """Fit model magnitude"""

        self.obj_type: int | None = None
        """The object type used to identify possible problems with a star or
           the source of data:
           0 = good, clean star (from MPOS), no known problem;
           1 = largest flag of any image = near overexposed star (from MPOS);
           2 = largest flag of any image = possible streak object (from MPOS);
           3 = high proper motion (HPM) star, match with external PM file (MPOS);
           4 = actually use external HPM data instead of UCAC4 observ.data
           (accuracy of positions varies between catalogs);
           5 = poor proper motion solution, report only CCD epoch position;
           6 = substitute poor astrometric results by FK6/Hip/Tycho-2 data;
           7 = added supplement star (no CCD data) from FK6/Hip/Tycho-2 data,
           and 2 stars added from high proper motion surveys;
           8 = high proper motion solution in UCAC4, star not matched with PPMXL;
           9 = high proper motion solution in UCAC4, discrepant PM to PPMXL
           (see discussion of flags 8,9 in redcution section 2e above)
        """

        self.double_star_flag: int | None = None
        """Double star flag overall classification:
           0 = single star;
           1 = component #1 of "good" double star;
           2 = component #2 of "good" double star;
           3 = blended image
        """

        self.double_star_type: int | None = None
        """Double star type:
           0 = no double star, not sufficient #pixels or elongation
           to even call double star fit subroutine;
           1 = elongated image but no more than 1 peak detected;
           2 = 2 separate peaks detected -> try double star fit;
           3 = secondary peak found on each side of primary;
           4 = case 1 after successful double fit (small separ. blended image);
           5 = case 2 after successful double fit (most likely real double);
           6 = case 3 after successful double fit (brighter secondary picked)
        """

        self.galaxy_match: float | None = None
        """LEDA galaxy match flag:
           This flag is either 0 (no match) or contains the log10 of
           the apparent total diameter for I-band (object size) information
           (unit = 0.1 arcmin) copied from the LEDA catalog (galaxies).
           A size value of less than 1 has been rounded up to 1.
        """

        self.extended_source: int | None = None
        """2MASS extended source flag:
           This flag is either 0 (no match) or contains the length of
           the semi-major axis of the fiducial ellipse at the K-band
           (object size) information copied from the 2MASS extended source
           catalog.
        """

        self.num_img_total: int | None = None
        """Total # of CCD images of this star"""

        self.num_img_used: int | None = None
        """# of CCD images used for this star.
           A zero for the number of used images indicates that all images
           have some "problem" (such as overexposure). In that case an unweighted
           mean over all available images (na) is taken to derive the mean
           position, while normally a weighted mean was calculated based on
           the "good" images, excluding possible problem images (nu <= na).
        """

        self.num_cat_pm: int | None = None
        """# catalogs (epochs) used for proper motions"""

        self.ra_mean_epoch: float | None = None
        """Central epoch for mean RA (calendar year)"""

        self.dec_mean_epoch: float | None = None
        """Central epoch for mean Dec (calendar year)"""

        self.cat_match: list[int] | None = None
        """A list of ints indicating which catalogs this star has matched against.
           There are 10 entries: Yale SPM, FK6-Hipparcos-Tycho, AC2000, AGK2 Bonn,
           AKG2 Hamburg, Zone Astrog., Black Birch, Lick Astrog., NPM Lick, and
           SPM YSJ1. See the comments in this file for more details.
        """

        self.apass_mag_b: float | None = None
        """B magnitude from APASS"""

        self.apass_mag_v: float | None = None
        """V magnitude from APASS"""

        self.apass_mag_g: float | None = None
        """G magnitude from APASS"""

        self.apass_mag_r: float | None = None
        """R magnitude from APASS"""

        self.apass_mag_i: float | None = None
        """I magnitude from APASS"""

        self.apass_mag_b_sigma: float | None = None
        """Uncertainty of B magnitude from APASS"""

        self.apass_mag_v_sigma: float | None = None
        """Uncertainty of V magnitude from APASS"""

        self.apass_mag_g_sigma: float | None = None
        """Uncertainty of G magnitude from APASS"""

        self.apass_mag_r_sigma: float | None = None
        """Uncertainty of R magnitude from APASS"""

        self.apass_mag_i_sigma: float | None = None
        """Uncertainty of I magnitude from APASS"""

        self.johnson_mag_b: float | None = None
        """The Johnson B magnitude derived from APASS measurements."""

        self.johnson_mag_v: float | None = None
        """The Johnson V magnitude derived from APASS measurements."""

        self.twomass_mag_j: float | None = None
        """J magnitude from 2MASS, or None if the star has no 2MASS J magnitude"""

        self.twomass_mag_h: float | None = None
        """H magnitude from 2MASS, or None if the star has no 2MASS H magnitude"""

        self.twomass_mag_k: float | None = None
        """K_s magnitude from 2MASS, or None if the star has no 2MASS K_s magnitude"""

        self.twomass_mag_j_sigma: float | None = None
        """Uncertainty of J magnitude from 2MASS, or None if the star lacks that
           magnitude or 2MASS did not give it an uncertainty (as for an upper limit)"""

        self.twomass_mag_h_sigma: float | None = None
        """Uncertainty of H magnitude from 2MASS, or None if the star lacks that
           magnitude or 2MASS did not give it an uncertainty (as for an upper limit)"""

        self.twomass_mag_k_sigma: float | None = None
        """Uncertainty of K_s magnitude from 2MASS, or None if the star lacks that
           magnitude or 2MASS did not give it an uncertainty (as for an upper limit)"""

        self.twomass_ph_qual_j: int | None = None
        """2MASS photometric quality of the J magnitude, or None if the star lacks
           that magnitude:
           0 = no ph_qual flag;
           1 = X, no valid brightness estimate;
           2 = U, upper limit on magnitude;
           3 = F, no reliable estimate of the photometric error;
           4 = E, goodness-of-fit quality of profile-fit poor;
           5 = A, valid measurement, SNR > 10 and error < 0.10857;
           6 = B, valid measurement, SNR > 7 and error < 0.15510;
           7 = C, valid measurement, SNR > 5 and error < 0.21714;
           8 = D, valid measurement, no SNR or error requirement
        """

        self.twomass_ph_qual_h: int | None = None
        """2MASS photometric quality of the H magnitude, or None if the star lacks
           that magnitude; the codes are those of :attr:`twomass_ph_qual_j`"""

        self.twomass_ph_qual_k: int | None = None
        """2MASS photometric quality of the K_s magnitude, or None if the star lacks
           that magnitude; the codes are those of :attr:`twomass_ph_qual_j`"""

        self.twomass_cc_flag_j: int | None = None
        """2MASS contamination and confusion flag of the J magnitude, or None if the
           star lacks that magnitude:
           0 = no artifacts or contamination;
           1 = p, source may be contaminated by a latent image;
           2 = c, photometric confusion;
           3 = d, diffraction spike confusion;
           4 = s, electronic stripe;
           5 = b, bandmerge confusion
        """

        self.twomass_cc_flag_h: int | None = None
        """2MASS contamination and confusion flag of the H magnitude, or None if the
           star lacks that magnitude; the codes are those of :attr:`twomass_cc_flag_j`"""

        self.twomass_cc_flag_k: int | None = None
        """2MASS contamination and confusion flag of the K_s magnitude, or None if
           the star lacks that magnitude; the codes are those of
           :attr:`twomass_cc_flag_j`"""

        self.id_str: str | None = None
        """A unique name indicating the position in the UCAC4 catalog"""

        self.id_str_ucac2: str | None = None
        """A unique name indicating the position in the UCAC2 catalog"""

    def __str__(self) -> str:
        """Return a multi-line, human-readable summary of the star.

        The summary of :class:`~starcat.Star` is followed by the UCAC4-specific
        attributes, starting on a new line. Attributes that are not filled in are shown
        as ``None``, or as ``NONE`` for the galaxy and extended source flags.
        :attr:`~starcat.Star.vmag`, the aperture magnitude, keeps the ``VMAG`` label
        every catalog's summary uses, so the lines of different catalogs' stars line up;
        :attr:`vmag_model`, the fit model magnitude, is labeled ``MODEL VMAG``. The
        2MASS line gives each band's magnitude and uncertainty, then the three bands'
        photometric quality grades and contamination flags as two three-character codes
        in J, H, K order, as 2MASS writes them (``-`` where a band has no grade or flag).
        """

        ret = Star.__str__(self) + '\n'

        ret += 'OBJTYPE '
        if self.obj_type is None:
            ret += 'None'
        else:
            ret += UCAC4Star.UCAC4_OBJ_TYPE_STRINGS[self.obj_type]
        ret += ' | '

        if self.vmag_model is None:
            ret += 'MODEL VMAG None'
        else:
            ret += f'MODEL VMAG {self.vmag_model:6.3f}'
        ret += '\n'

        ret += 'DBL STAR FLAG='
        if self.double_star_flag is None:
            ret += 'None'
        else:
            ret += UCAC4Star.UCAC4_DOUBLE_STAR_FLAG_STRINGS[self.double_star_flag]

        ret += ' TYPE='
        if self.double_star_type is None:
            ret += 'None'
        else:
            ret += UCAC4Star.UCAC4_DOUBLE_STAR_TYPE_STRINGS[self.double_star_type]

        ret += ' | GALAXY '
        if self.galaxy_match is None:
            ret += 'NONE'
        elif self.galaxy_match:
            ret += 'Yes'
        else:
            ret += 'No'

        ret += ' | EXT SOURCE '
        if self.extended_source is None:
            ret += 'NONE'
        elif self.extended_source:
            ret += 'Yes'
        else:
            ret += 'No'
        ret += '\n'

        ret += 'APASS '
        if self.apass_mag_b is None:
            ret += 'B None '
        else:
            ret += f'B {self.apass_mag_b:6.3f} +/- {self.apass_mag_b_sigma:6.3f} '

        if self.apass_mag_v is None:
            ret += 'V None '
        else:
            ret += f'V {self.apass_mag_v:6.3f} +/- {self.apass_mag_v_sigma:6.3f} '

        if self.apass_mag_g is None:
            ret += 'G None '
        else:
            ret += f'G {self.apass_mag_g:6.3f} +/- {self.apass_mag_g_sigma:6.3f} '

        if self.apass_mag_r is None:
            ret += 'R None '
        else:
            ret += f'R {self.apass_mag_r:6.3f} +/- {self.apass_mag_r_sigma:6.3f} '

        if self.apass_mag_i is None:
            ret += 'I None'
        else:
            ret += f'I {self.apass_mag_i:6.3f} +/- {self.apass_mag_i_sigma:6.3f}'

        ret += '\n'

        if self.johnson_mag_b is None or self.johnson_mag_v is None:
            ret += 'JOHNSON B None V None'
        else:
            ret += f'JOHNSON B {self.johnson_mag_b:6.3f} V {self.johnson_mag_v:6.3f}'
        ret += '\n'

        twomass = [('J', self.twomass_mag_j, self.twomass_mag_j_sigma,
                    self.twomass_ph_qual_j, self.twomass_cc_flag_j),
                   ('H', self.twomass_mag_h, self.twomass_mag_h_sigma,
                    self.twomass_ph_qual_h, self.twomass_cc_flag_h),
                   ('K', self.twomass_mag_k, self.twomass_mag_k_sigma,
                    self.twomass_ph_qual_k, self.twomass_cc_flag_k)]
        ret += '2MASS'
        for name, mag, sigma, _, _ in twomass:
            if mag is None:
                ret += f' {name} None'
            else:
                ret += f' {name} {mag:6.3f} +/- '
                ret += 'None' if sigma is None else f'{sigma:6.3f}'
        quals = [q for _, _, _, q, _ in twomass]
        flags = [c for _, _, _, _, c in twomass]
        if any(q is not None for q in quals) or any(c is not None for c in flags):
            ret += ' QUAL ' + ''.join(
                '-' if not q else UCAC4Star.UCAC4_2MASS_PH_QUAL_STRINGS[q]
                for q in quals)
            ret += ' CC ' + ''.join(
                '-' if c is None else UCAC4Star.UCAC4_2MASS_CC_FLAG_STRINGS[c]
                for c in flags)
        ret += '\n'

        return ret

#        TODO
#        self.cat_match = None
#        self.num_img_total = None
#        self.num_img_used = None
#        self.num_cat_pm = None
#        self.ra_mean_epoch = None
#        self.dec_mean_epoch = None
#        self.id_str = None
#        self.id_str_ucac2 = None


#col byte item   fmt unit       explanation                            notes
#---------------------------------------------------------------------------
# 1  1- 4 ra     I*4 mas        right ascension at  epoch J2000.0 (ICRS) (1)
# 2  5- 8 spd    I*4 mas        south pole distance epoch J2000.0 (ICRS) (1)
# 3  9-10 magm   I*2 millimag   UCAC fit model magnitude                 (2)
# 4 11-12 maga   I*2 millimag   UCAC aperture  magnitude                 (2)
# 5 13    sigmag I*1 1/100 mag  error of UCAC magnitude                  (3)
# 6 14    objt   I*1            object type                              (4)
# 7 15    cdf    I*1            combined double star flag                (5)
#         15 bytes
# 8 16    sigra  I*1 mas        s.e. at central epoch in RA (*cos Dec)   (6)
# 9 17    sigdc  I*1 mas        s.e. at central epoch in Dec             (6)
#10 18    na1    I*1            total # of CCD images of this star
#11 19    nu1    I*1            # of CCD images used for this star       (7)
#12 20    cu1    I*1            # catalogs (epochs) used for proper motions
#          5 bytes
#13 21-22 cepra  I*2 0.01 yr    central epoch for mean RA, minus 1900
#14 23-24 cepdc  I*2 0.01 yr    central epoch for mean Dec,minus 1900
#15 25-26 pmrac  I*2 0.1 mas/yr proper motion in RA*cos(Dec)             (8)
#16 27-28 pmdc   I*2 0.1 mas/yr proper motion in Dec
#17 29    sigpmr I*1 0.1 mas/yr s.e. of pmRA * cos Dec                   (9)
#18 30    sigpmd I*1 0.1 mas/yr s.e. of pmDec                            (9)
#         10 bytes
#19 31-34 pts_key I*4           2MASS unique star identifier            (10)
#20 35-36 j_m    I*2 millimag   2MASS J  magnitude
#21 37-38 h_m    I*2 millimag   2MASS H  magnitude
#22 39-40 k_m    I*2 millimag   2MASS K_s magnitude
#23 41    icqflg I*1            2MASS cc_flg*10 + ph_qual flag for J    (11)
#24 42     (2)   I*1            2MASS cc_flg*10 + ph_qual flag for H    (11)
#25 43     (3)   I*1            2MASS cc_flg*10 + ph_qual flag for K_s  (11)
#26 44    e2mpho I*1 1/100 mag  error 2MASS J   magnitude               (12)
#27 45     (2)   I*1 1/100 mag  error 2MASS H   magnitude               (12)
#28 46     (3)   I*1 1/100 mag  error 2MASS K_s magnitude               (12)
#         16 bytes
#29 47-48 apasm  I*2 millimag   B magnitude from APASS                  (13)
#30 49-50  (2)   I*2 millimag   V magnitude from APASS                  (13)
#31 51-52  (3)   I*2 millimag   g magnitude from APASS                  (13)
#32 53-54  (4)   I*2 millimag   r magnitude from APASS                  (13)
#33 55-56  (5)   I*2 millimag   i magnitude from APASS                  (13)
#34 57    apase  I*1 1/100 mag  error of B magnitude from APASS         (14)
#35 58     (2)   I*1 1/100 mag  error of V magnitude from APASS         (14)
#36 59     (3)   I*1 1/100 mag  error of g magnitude from APASS         (14)
#37 60     (4)   I*1 1/100 mag  error of r magnitude from APASS         (14)
#38 61     (5)   I*1 1/100 mag  error of i magnitude from APASS         (14)
#39 62    gcflg  I*1            Yale SPM g-flag*10  c-flag              (15)
#         16 bytes
#40 63-66 icf(1) I*4            FK6-Hipparcos-Tycho source flag         (16)
#41       icf(2) ..             AC2000       catalog match flag         (17)
#42       icf(3) ..             AGK2 Bonn    catalog match flag         (17)
#43       icf(4) ..             AKG2 Hamburg catalog match flag         (17)
#44       icf(5) ..             Zone Astrog. catalog match flag         (17)
#45       icf(6) ..             Black Birch  catalog match flag         (17)
#46       icf(7) ..             Lick Astrog. catalog match flag         (17)
#47       icf(8) ..             NPM  Lick    catalog match flag         (17)
#48       icf(9) ..             SPM  YSJ1    catalog match flag         (17)
#          4 bytes
#49 67    leda   I*1            LEDA galaxy match flag                  (18)
#50 68    x2m    I*1            2MASS extend.source flag                (19)
#51 69-72 rnm    I*4            unique star identification number       (20)
#52 73-74 zn2    I*2            zone number of UCAC2 (0 = no match)     (21)
#53 75-78 rn2    I*4            running record number along UCAC2 zone  (21)

# The zone files are little-endian regardless of the host
UCAC4_FMT = '<iihhbbbbbbbbhhhhbbihhhbbbbbbhhhhhbbbbbbibbihi'
UCAC4_RECORD_SIZE = 78
assert struct.calcsize(UCAC4_FMT) == UCAC4_RECORD_SIZE

UCAC4_FMT_RA = '<i'
UCAC4_RECORD_SIZE_RA = 4
assert struct.calcsize(UCAC4_FMT_RA) == UCAC4_RECORD_SIZE_RA

# The magnitude field value (millimag) for "no data"
_UCAC4_NO_MAG = 20000

# The 2MASS magnitude error field value for "no error estimate"
_UCAC4_2MASS_NO_ERROR = 99


def _decode_2mass(mag: int,
                  flag: int,
                  error: int) -> tuple[float | None, float | None, int | None, int | None]:
    """Decode the 2MASS fields of one bandpass of a UCAC4 record.

    Parameters:
        mag: The magnitude field (millimag).
        flag: The combined flag field (cc_flg * 10 + ph_qual).
        error: The magnitude error field (1/100 mag).

    Returns:
        The magnitude, its uncertainty, the photometric quality flag, and the
        contamination and confusion flag. All four are None if the magnitude is the
        "no data" value; the uncertainty alone is None if the error is the "no error
        estimate" value.
    """

    if mag == _UCAC4_NO_MAG:
        return None, None, None, None
    sigma = None if error == _UCAC4_2MASS_NO_ERROR else error * .01
    return mag * .001, sigma, flag % 10, flag // 10


class UCAC4StarCatalog(StarCatalog):
    """A UCAC4 star catalog.

    This class adds the following options to `find_stars` and `count_stars`::

        require_clean (bool, default True): Return only "clean" stars. Skip stars
            that are streaks or have high proper motion that is not matched
            or discrepant.
        allow_double (bool, default True): If True, include double stars.
        allow_galaxy (bool, default False): If True, include galaxies.
        require_pm (bool, default True): If True, only return stars with measured proper
            motion.
        return_everything (bool, default False): If True, override the above options to
            return all stars and galaxies.
        optimize_ra (bool, default True): Optimize searching of RA through zone files.
            Only useful for internal development.
    """

    def __init__(self,
                 dir: str | Path | FCPath | None = None) -> None:
        """Create a UCAC4StarCatalog.

        Parameters:
            dir: The path to the star catalog directory (may be a URL). Within
                this directory should be the directory ``u4b``.
        """

        super().__init__()

        if dir is None:
            self._dirname = FCPath(os.environ['UCAC4_PATH'])
        else:
            self._dirname = FCPath(dir)
        self.debug_level = 0

    def _find_stars(self,
                    ra_min: float,
                    ra_max: float,
                    dec_min: float,
                    dec_max: float,
                    vmag_min: float | None = None,
                    vmag_max: float | None = None,
                    full_result: bool = True,
                    **kwargs: Any) -> Iterator[UCAC4Star]:

        # We do this here instead of as specific arguments because it works better
        # with mypy
        require_clean: bool = kwargs.pop('require_clean', True)
        allow_double: bool = kwargs.pop('allow_double', True)
        allow_galaxy: bool = kwargs.pop('allow_galaxy', False)
        require_pm: bool = kwargs.pop('require_pm', True)
        return_everything: bool = kwargs.pop('return_everything', False)
        optimize_ra: bool = kwargs.pop('optimize_ra', True)

        start_znum = int(max(np.floor((np.degrees(dec_min)+90)*5)+1, 1))
        # The 1e-9 (2e-10 degrees) keeps a dec_max that falls exactly on a zone
        # boundary from opening the zone above it, which can contain no stars
        # within the search box. It has to be large enough to survive the
        # round-trip conversion of the boundary to radians and back.
        end_znum = int(min(np.floor((np.degrees(dec_max)+90)*5-1e-9)+1, 900))

        for znum in range(start_znum, end_znum+1):
            fn = self._zone_filename(znum)
            with fn.open(mode='rb') as fp:
                yield from self._find_stars_one_file(znum, fp,
                                                     ra_min, ra_max,
                                                     dec_min, dec_max,
                                                     vmag_min=vmag_min,
                                                     vmag_max=vmag_max,
                                                     require_clean=require_clean,
                                                     allow_double=allow_double,
                                                     allow_galaxy=allow_galaxy,
                                                     require_pm=require_pm,
                                                     return_everything=return_everything,
                                                     optimize_ra=optimize_ra,
                                                     full_result=full_result)

    def _find_stars_one_file(self,
                             znum: int,
                             fp: Any,
                             ra_min: float,
                             ra_max: float,
                             dec_min: float,
                             dec_max: float,
                             vmag_min: float | None = None,
                             vmag_max: float | None = None,
                             require_clean: bool = True,
                             allow_double: bool = False,
                             allow_galaxy: bool = False,
                             require_pm: bool = True,
                             return_everything: bool = False,
                             optimize_ra: bool = True,
                             full_result: bool = True,
                             **kwargs: Any) -> Iterator[UCAC4Star]:
        """Yield the results for a single zone."""

        if return_everything:
            require_clean = False
            allow_double = True
            allow_galaxy = True
            require_pm = False

        if optimize_ra:
            rec_num = self._find_starting_ra(fp, ra_min)  # 0-based
        else:
            rec_num = 0

        while True:
            record = fp.read(UCAC4_RECORD_SIZE)
            if len(record) != UCAC4_RECORD_SIZE:
                break
            rec_num += 1  # This makes rec_num 1-based
            parsed = struct.unpack(UCAC4_FMT, record)
            star = UCAC4Star()

            ###########
            # RA, DEC #
            ###########

# 1  1- 4 ra     I*4 mas        right ascension at  epoch J2000.0 (ICRS) (1)
# 2  5- 8 spd    I*4 mas        south pole distance epoch J2000.0 (ICRS) (1)
#    Note  (1):  Positions are on the International Celestial Reference
#    System (ICRS) as represented by the Hipparcos / Tycho-2  catalogs.
#    The epoch for the positions of all stars is J2000.0; the weighted
#    mean catalog position was updated using the provided proper
#    motions.  The observational UCAC position is but one of several
#    going into these values and is not given in the UCAC4; thus the
#    original UCAC observation cannot be recovered from these data.
#    The declination is given in south pole distance (spd) and can be
#    converted back to a true declination by subtracting 324000000 mas.
            star.ra = cast(float, parsed[0] * MAS_TO_RAD)
            star.dec = cast(float, parsed[1] * MAS_TO_RAD - HALFPI)
            if star.ra >= ra_max:
                # RA is in ascending order in the file
                if self.debug_level > 1:
                    print('ID', parsed[42], 'SKIPPED RA AND REST OF FILE', star.ra)
                break
            if (star.ra < ra_min or
                    star.dec < dec_min or star.dec >= dec_max):
                if self.debug_level > 1:
                    print('ID', parsed[42], 'SKIPPED RA/DEC', star.ra, star.dec)
                continue

            #############
            # MAGNITUDE #
            #############

# 3  9-10 magm   I*2 millimag   UCAC fit model magnitude                 (2)
# 4 11-12 maga   I*2 millimag   UCAC aperture  magnitude                 (2)
# 5 13    sigmag I*1 1/100 mag  error of UCAC magnitude                  (3)
#    Note  (2):  Unknown, or unrealistic photometric results are set to
#    magnitude = 20 (20000 mmag entry in catalog).  Systematic errors
#    are expected to be below 0.1 mag for magm,maga photometric results
#    obtained from the UCAC CCD pixel data.  The aperture photometry
#    is considered more robust, particularly for "odd" cases, while
#    the model fit magnitude is expected to be more accurate for
#    "well behaved" stars.
#
#    Note  (3):  A value of 99 for error in magnitude means "no data".
#    For many stars a photometric error based on the scatter from
#    individual observations of that star on different CCD frames
#    could be obtained.  A model error was also attempted to be
#    assigned, based on the S/N ratio.  The error quoted here is
#    the larger of the 2.  If that error exceeds 0.9 mag the error
#    was set to 0.9 mag (= value 90 in catalog data, unit = 10 mmag).
            if parsed[2] == 20000:
                star.vmag_model = None
            else:
                star.vmag_model = parsed[2] / 1000.
            if parsed[3] == 20000:
                star.vmag = None
            else:
                star.vmag = parsed[3] / 1000.
            if parsed[4] == 99:
                star.vmag_sigma = None
            else:
                star.vmag_sigma = parsed[4] / 100.
            if vmag_min is not None and (star.vmag is None or star.vmag < vmag_min):
                if self.debug_level > 1:
                    print('ID', parsed[42], 'SKIPPED MODEL MAG', star.vmag_model)
                continue
            if vmag_max is not None and (star.vmag is None or star.vmag > vmag_max):
                if self.debug_level > 1:
                    print('ID', parsed[42], 'SKIPPED MODEL MAG', star.vmag_model)
                continue

            ###############
            # OBJECT TYPE #
            ###############

# 6 14    objt   I*1            object type                              (4)
#    Note  (4):  The object type flag is used to identify possible problems
#    with a star or the source of data.  Of the individual image flags
#    the one with the largest value (worst problem case) is propagated
#    into this object type flag, unless it is superseded by an overriding
#    flag at the combined image stage.
#    The object type flag has the following meaning:
#
#    0 = good, clean star (from MPOS), no known problem
#    1 = largest flag of any image = near overexposed star (from MPOS)
#    2 = largest flag of any image = possible streak object (from MPOS)
#    3 = high proper motion (HPM) star, match with external PM file (MPOS)
#    4 = actually use external HPM data instead of UCAC4 observ.data
#          (accuracy of positions varies between catalogs)
#    5 = poor proper motion solution, report only CCD epoch position
#    6 = substitute poor astrometric results by FK6/Hip/Tycho-2 data
#    7 = added supplement star (no CCD data) from FK6/Hip/Tycho-2 data,
#         and 2 stars added from high proper motion surveys
#    8 = high proper motion solution in UCAC4, star not matched with PPMXL
#    9 = high proper motion solution in UCAC4, discrepant PM to PPMXL
#     (see discussion of flags 8,9 in reduction section 2e above)
            star.obj_type = parsed[5]
            if (require_clean and
                (star.obj_type in (UCAC4Star.UCAC4_OBJ_TYPE_STREAK,
                                   UCAC4Star.UCAC4_OBJ_TYPE_HPM_NOT_MATCHED,
                                   UCAC4Star.UCAC4_OBJ_TYPE_HPM_DISCREPANT))):
                # Use with extreme caution
                if self.debug_level:
                    print('ID', parsed[42], 'SKIPPED NOT CLEAN', star.obj_type)
                continue

            #############################
            # COMBINED DOUBLE STAR FLAG #
            #############################

# 7 15    cdf    I*1            combined double star flag                (5)
#    Note  (5):  The cdf flag is a combined double star flag used to indicate
#    the type/quality of double star fit.  It is a combination of 2 flags,
#    cdf = 10 * dsf + dst  with the following meaning:
#
#    dsf = double star flag = overall classification
#      0 = single star
#      1 = component #1 of "good" double star
#      2 = component #2 of "good" double star
#      3 = blended image
#
#    dst = double star type, from pixel data image profile fits,
#           largest value of all images used for this star
#      0 = no double star, not sufficient #pixels or elongation
#           to even call double star fit subroutine
#      1 = elongated image but no more than 1 peak detected
#      2 = 2 separate peaks detected -> try double star fit
#      3 = secondary peak found on each side of primary
#      4 = case 1 after successful double fit (small separ. blended image)
#      5 = case 2 after successful double fit (most likely real double)
#      6 = case 3 after successful double fit (brighter secondary picked)
#
#    A word of caution: often a dsf= 1 or 2 image is paired with a dsf= 3.
#    If for a star any of the several images reveals a "blended image",
#    that higher dsf=3 flag is carried into the output file.  This can
#    happen for a regular double star with unique components 1 and 2.
#    A flag dsf=3 means this could be component 1 or 2 but at least on
#    one CCD frame a blended image was detected.  This blend could be
#    with the other component, or a spurious image or artifact.
#    The double star flags need to be interpreted with caution; anything
#    but a zero means "likely some double star component or blended image".
            cdf = parsed[6]
            if not allow_double and cdf != 0:
                if self.debug_level:
                    print('ID', parsed[42], 'SKIPPED DOUBLE', cdf)
                continue
            star.double_star_flag = cdf // 10
            star.double_star_type = cdf % 10

            #################################
            # GALAXIES AND EXTENDED SOURCES #
            #################################

#(41)49 67    leda   I*1            LEDA galaxy match flag                  (18)
#(42)50 68    x2m    I*1            2MASS extend.source flag                (19)
#    Note (18):  This flag is either 0 (no match) or contains the log10 of
#    the apparent total diameter for I-band (object size) information
#    (unit = 0.1 arcmin) copied from the LEDA catalog (galaxies).
#    A size value of less than 1 has been rounded up to 1.
#
#    Note (19):  This flag is either 0 (no match) or contains the length of
#    the semi-major axis of the fiducial ellipse at the K-band
#    (object size) information copied from the 2MASS extended source
#    catalog.
            star.galaxy_match = parsed[40]
            star.extended_source = parsed[41]  # XXX What units is this in?
            if not allow_galaxy and (star.galaxy_match or star.extended_source):
                if self.debug_level:
                    print('ID', parsed[42], 'SKIPPED GALAXY/EXTENDED',
                          star.galaxy_match, star.extended_source)
                continue
            if star.galaxy_match:
                star.galaxy_match = 10.**star.galaxy_match / 10. / 60.  # Degrees

            #################
            # PROPER MOTION #
            #################

#15 25-26 pmrac  I*2 0.1 mas/yr proper motion in RA*cos(Dec)             (8)
#16 27-28 pmdc   I*2 0.1 mas/yr proper motion in Dec
#17 29    sigpmr I*1 0.1 mas/yr s.e. of pmRA * cos Dec                   (9)
#18 30    sigpmd I*1 0.1 mas/yr s.e. of pmDec                            (9)
#    Note  (8):  A value of 32767 for either proper motion component means
#    the real PM of that star is larger and found in the extra table
#    file  u4hpm.dat (32 stars, ASCII).  The cross reference is established
#    by the unique, modified MPOS number (column 51 of main data file),
#    which is also given on the HPM supplement stars file.
#    For stars without valid proper motion the proper motion data are set
#    to 0.  However, valid proper motions can also be 0.  The "no data"
#    case is indicated by the sigma proper motion columns (see below).
#
#    Note  (9):  Values in the binary data files are represented as signed,
#    1-byte integer (range -128 to 127).  Add 128 to bring those values
#    to the range of 0 to 255, which is the error in proper motion in
#    unit of 0.1 mas/yr, with the following exception.
#    Data entries above 250 indicate larger errors as follows:
#    251 --> 275 = 27.5 mas/yr
#    252 --> 325 = 32.5 mas/yr
#    253 --> 375 = 37.5 mas/yr
#    254 --> 450 = 45.0 mas/yr
#    255 --> "no data" = set to 500 for output tables
#
#    For astrometric data copied from the FK6, Hipparcos and Tycho-2
#    catalogs a mean error in positions was adopted depending on input
#    catalog and the brightness of the star rather than giving the
#    individual star's error quoted in those catalogs.
            star.pm_rac = parsed[14] * 0.1 * MAS_TO_RAD * YEAR_TO_SEC
            star.pm_ra = star.pm_rac / np.cos(star.dec)
            star.pm_dec = parsed[15] * 0.1 * MAS_TO_RAD * YEAR_TO_SEC

            if parsed[14] == 32767 or parsed[15] == 32767:
                # PM is too large and needs to be looked up in another
                # table, which we don't support yet. XXX
                star.pm_rac = None
                star.pm_ra = None
                star.pm_dec = None

            prse = parsed[16]+128
            pdse = parsed[17]+128
            star.pm_rac_sigma = prse * 0.1 * MAS_TO_RAD * YEAR_TO_SEC
            star.pm_dec_sigma = pdse * 0.1 * MAS_TO_RAD * YEAR_TO_SEC
            if prse == 251:
                star.pm_rac_sigma = 27.5 * MAS_TO_RAD * YEAR_TO_SEC
            elif prse == 252:
                star.pm_rac_sigma = 32.5 * MAS_TO_RAD * YEAR_TO_SEC
            elif prse == 253:
                star.pm_rac_sigma = 37.5 * MAS_TO_RAD * YEAR_TO_SEC
            elif prse == 254:
                star.pm_rac_sigma = 45.0 * MAS_TO_RAD * YEAR_TO_SEC
            elif prse == 255:
                star.pm_rac_sigma = None
                if star.pm_rac == 0:
                    star.pm_rac = None
                    star.pm_ra = None
            if star.pm_rac_sigma is None:
                star.pm_ra_sigma = None
            else:
                star.pm_ra_sigma = (star.pm_rac_sigma /
                                    np.cos(star.dec))

            if pdse == 251:
                star.pm_dec_sigma = 27.5 * MAS_TO_RAD
            elif pdse == 252:
                star.pm_dec_sigma = 32.5 * MAS_TO_RAD
            elif pdse == 253:
                star.pm_dec_sigma = 37.5 * MAS_TO_RAD
            elif pdse == 254:
                star.pm_dec_sigma = 45.0 * MAS_TO_RAD
            elif pdse == 255:
                star.pm_dec_sigma = None
                if star.pm_dec == 0:
                    star.pm_dec = None

            if require_pm and (star.pm_ra is None or star.pm_dec is None):
                if self.debug_level:
                    print('ID', parsed[42], 'SKIPPED NO PM', parsed[14:18])
                continue

            #################################
            #################################
            ### END OF SELECTION CRITERIA ###
            #################################
            #################################

            if not full_result:
                if self.debug_level:
                    print('ID', parsed[42], 'OK!')
                yield star
                continue

            ###########################
            # RA/DEC SYSTEMATIC ERROR #
            ###########################

# 8 16    sigra  I*1 mas        s.e. at central epoch in RA (*cos Dec)   (6)
# 9 17    sigdc  I*1 mas        s.e. at central epoch in Dec             (6)
#    Note  (6):  The range of values here is 1 to 255 which is represented
#    as a signed 1-byte integer (range -127 to 127); thus add 128 to the
#    integer number found in the data file.  There is no 0 mas value;
#    data less than 1 mas have been set to 1 mas.  Original data larger
#    than 255 mas have been set to 255.
#    If the astrometric data for a star was substituted from an external
#    catalog like Hipparcos, Tycho or high proper motion data, a mean
#    error in position and proper motion depending on the catalog and
#    magnitude of the star was adopted.
            star.rac_sigma = (parsed[7]+128.) * MAS_TO_RAD  # RA * COS(DEC)
            star.ra_sigma = star.rac_sigma / np.cos(star.dec)
            star.dec_sigma = (parsed[8]+128.) * MAS_TO_RAD

            ##############
            # IMAGE INFO #
            ##############

#10 18    na1    I*1            total # of CCD images of this star
#11 19    nu1    I*1            # of CCD images used for this star       (7)
#12 20    cu1    I*1            # catalogs (epochs) used for proper motions
#    Note  (7):  A zero for the number of used images indicates that all images
#    have some "problem" (such as overexposure). In that case an unweighted
#    mean over all available images (na) is taken to derive the mean
#    position, while normally a weighted mean was calculated based on
#    the "good" images, excluding possible problem images (nu <= na).
            star.num_img_total = parsed[9]
            star.num_img_used = parsed[10]
            star.num_cat_pm = parsed[11]

            #########
            # EPOCH #
            #########

#13 21-22 cepra  I*2 0.01 yr    central epoch for mean RA, minus 1900
#14 23-24 cepdc  I*2 0.01 yr    central epoch for mean Dec,minus 1900
            star.ra_mean_epoch = parsed[12] * 0.01 + 1900
            star.dec_mean_epoch = parsed[13] * 0.01 + 1900

            ##############
            # 2MASS DATA #
            ##############

#19 31-34 pts_key I*4           2MASS unique star identifier            (10)
#20 35-36 j_m    I*2 millimag   2MASS J  magnitude
#21 37-38 h_m    I*2 millimag   2MASS H  magnitude
#22 39-40 k_m    I*2 millimag   2MASS K_s magnitude
#23 41    icqflg I*1            2MASS cc_flg*10 + ph_qual flag for J    (11)
#24 42     (2)   I*1            2MASS cc_flg*10 + ph_qual flag for H    (11)
#25 43     (3)   I*1            2MASS cc_flg*10 + ph_qual flag for K_s  (11)
#26 44    e2mpho I*1 1/100 mag  error 2MASS J   magnitude               (12)
#27 45     (2)   I*1 1/100 mag  error 2MASS H   magnitude               (12)
#28 46     (3)   I*1 1/100 mag  error 2MASS K_s magnitude               (12)
#    Note (10):  The 2MASS items copied into UCAC4 are described at
#    pegasus.astro.umass.edu/ipac_wget/releases/allsky/doc/sec2_2a.html
#
#    Note (11):  For each 2MASS bandpass a combined flag was created
#    (cc_flg*10 + ph_qual) consisting of the contamination flag (0 to 5)
#    and the photometric quality flag (0 to 8).
#
#    0 =  cc_flg  2MASS 0, no artifacts or contamination
#    1 =  cc_flg  2MASS p, source may be contaminated by a latent image
#    2 =  cc_flg  2MASS c, photometric confusion
#    3 =  cc_flg  2MASS d, diffraction spike confusion
#    4 =  cc_flg  2MASS s, electronic stripe
#    5 =  cc_flg  2MASS b, bandmerge confusion
#
#    0 =  no ph_qual flag
#    1 =  ph_qual 2MASS X, no valid brightness estimate
#    2 =  ph_qual 2MASS U, upper limit on magnitude
#    3 =  ph_qual 2MASS F, no reliable estimate of the photometric error
#    4 =  ph_qual 2MASS E, goodness-of-fit quality of profile-fit poor
#    5 =  ph_qual 2MASS A, valid measurement, [jhk]snr>10 AND [jhk]cmsig<0.10857
#    6 =  ph_qual 2MASS B, valid measurement, [jhk]snr> 7 AND [jhk]cmsig<0.15510
#    7 =  ph_qual 2MASS C, valid measurement, [jhk]snr> 5 AND [jhk]cmsig<0.21714
#    8 =  ph_qual 2MASS D, valid measurement, no [jhk]snr OR [jhk]cmsig req.
#
#    For example icqflg = 05 is decoded to be cc_flg=0, and ph_qual=5, meaning
#    no artifacts or contamination from cc_flg and 2MASS qual flag = "A" .
#
#    Note (12):  The photometric errors from 2MASS were rounded by 1 digit
#    here to fit into fewer bytes (1/100 mag instead of millimag).
#    These data were taken from the j_msigcom, h_msigcom, and k_msigcom columns
#    of the 2MASS point source catalog.  See note (10).
#
#    The catalog documentation does not give "no data" values for these. In
#    the zone files a star with no 2MASS match (pts_key = 0) has 20000 for all
#    three magnitudes and 0 for the flags and errors, and an error of 99 marks
#    a magnitude 2MASS did not give an error for: every one with ph_qual U (an
#    upper limit) or F, and a few with E or D.
            (star.twomass_mag_j, star.twomass_mag_j_sigma,
             star.twomass_ph_qual_j, star.twomass_cc_flag_j) = _decode_2mass(
                 parsed[19], parsed[22], parsed[25])
            (star.twomass_mag_h, star.twomass_mag_h_sigma,
             star.twomass_ph_qual_h, star.twomass_cc_flag_h) = _decode_2mass(
                 parsed[20], parsed[23], parsed[26])
            (star.twomass_mag_k, star.twomass_mag_k_sigma,
             star.twomass_ph_qual_k, star.twomass_cc_flag_k) = _decode_2mass(
                 parsed[21], parsed[24], parsed[27])

            ##############
            # APASS DATA #
            ##############

#29 47-48 apasm  I*2 millimag   B magnitude from APASS                  (13)
#30 49-50  (2)   I*2 millimag   V magnitude from APASS                  (13)
#31 51-52  (3)   I*2 millimag   g magnitude from APASS                  (13)
#32 53-54  (4)   I*2 millimag   r magnitude from APASS                  (13)
#33 55-56  (5)   I*2 millimag   i magnitude from APASS                  (13)
#34 57    apase  I*1 1/100 mag  error of B magnitude from APASS         (14)
#35 58     (2)   I*1 1/100 mag  error of V magnitude from APASS         (14)
#36 59     (3)   I*1 1/100 mag  error of g magnitude from APASS         (14)
#37 60     (4)   I*1 1/100 mag  error of r magnitude from APASS         (14)
#38 61     (5)   I*1 1/100 mag  error of i magnitude from APASS         (14)
#    Note (13):  Data are from the AAVSO Photometric all-sky survey (APASS)
#    DR6 plus single observation stars kindly provided by A.Henden.
#    A magnitude entry of 20000 indicates "no data".  For bright stars
#    the  apasm(1) = B mag and apasm(2) = V mag columns contain the
#    Hipparcos/Tycho Bt and Vt mags respectively, whenever there is no
#    APASS B or V available and valid Bt or Vt mags were found.
#    For the bright supplement stars the same was done.  All thses cases
#    are identified by apasm(1) < 20000 and apase(1) = 0  for B mags,
#    and similarly for apasm(2) < 20000 and apase(2) = 0  for V mags.
#    For over 10,000 stars no Vt mag was available and the V mag from Tycho
#    was used instead.
#
#    Note (14):  Positive errors are from the official release data error
#    estimates (at least 2 observations per star).  Formal, S/N estimated
#    errors for single observations are multiplied by -1 for this column.
#    The valid range for each APASS magnitude error is +-90 = +-0.90 mag.
#    For "no data" (i.e. magnitude = 20000 = 20.0 mag) the error is set to 99.
# ============================================================================
#    APASS is described in:
#
#        Henden, A. A., et al. 2009, The AAVSO Photometric All-Sky Survey,
#        AAS 214, 0702.
#
#        Henden, A. A., et al. 2010, New Results from the AAVSO Photometric
#        All Sky Survey, AAS 215, 47011.
#
#        Henden, A. A., et al. 2011,The AAVSO Photometric All-Sky Survey,
#        in prep.
#
#        Smith, T. C., et al. 2010, AAVSO Photometric All-Sky Survey
#        Implementation at the Dark Ridge Observatory, SAS.
#
#    APASS provides magnitudes in five pass bands: Johnson B and V, and Sloan
#    g', r', and i'.
#
#    The Johnson system is described in:
#
#        Johnson, H.L. and Morgan, W.W. 1953, The Astrophysical Journal, 117,
#        313
#
#    Johnson filter transmission data can be found at:
#
#        http://obswww.unige.ch/gcpd/filters/fil01.html
#
#        ftp://obsftp.unige.ch/pub/mermio/filters/ph01.Bj
#        ftp://obsftp.unige.ch/pub/mermio/filters/ph01.Vj
#
#    The SDSS photometric system is described in:
#
#        Fukugita, M. et al. 1996, The Astronomical Journal, 111, 1748
#
#    SDSS filter transmission data can be found at:
#
#        http://www.sdss.org/dr1/instruments/imager/index.html#filters
#
#        http://www.sdss.org/dr1/instruments/imager/filters/g.dat
#        http://www.sdss.org/dr1/instruments/imager/filters/r.dat
#        http://www.sdss.org/dr1/instruments/imager/filters/i.dat
#
#    The Tycho-2 photometric system is described in:
#
#        The Hipparcos and Tycho Catalogues, ESA SP-1200, Vol. 1, June 1997.
#
#    Bt and Vt filter transmission data is shown in Table 1.3.1 of SP-1200.
#
#    ESA SP-1200 p. 57 provides the following conversion from Tycho V_T and B_T
#    to Johnson V, B:
#
#        V_J = V_T - 0.090 * (B_T - V_T)
#        (B_J - V_J) = 0.850 * (B_T - V_T)
#            or
#        B_J = V_J + 0.850 * (B_T - V_T)
#
#    These transformations fail for M-type stars and apply only to unreddened
#    stars.
            if parsed[28] != 20000:
                star.apass_mag_b = parsed[28] * .001
            if parsed[29] != 20000:
                star.apass_mag_v = parsed[29] * .001
            if parsed[30] != 20000:
                star.apass_mag_g = parsed[30] * .001
            if parsed[31] != 20000:
                star.apass_mag_r = parsed[31] * .001
            if parsed[32] != 20000:
                star.apass_mag_i = parsed[32] * .001
            star.apass_mag_b_sigma = parsed[33] * .01
            star.apass_mag_v_sigma = parsed[34] * .01
            star.apass_mag_g_sigma = parsed[35] * .01
            star.apass_mag_r_sigma = parsed[36] * .01
            star.apass_mag_i_sigma = parsed[37] * .01

            star.johnson_mag_b = star.apass_mag_b
            star.johnson_mag_v = star.apass_mag_v

            if (star.apass_mag_b is not None and
                    parsed[33] == 0 and
                    star.apass_mag_v is not None and
                    parsed[34] == 0):
                star.johnson_mag_v = (star.apass_mag_v -
                                      0.09 * (star.apass_mag_b -
                                              star.apass_mag_v))
                star.johnson_mag_b = (star.johnson_mag_v +
                                      0.85 * (star.apass_mag_b -
                                              star.apass_mag_v))

#29 47-48 apasm  I*2 millimag   B magnitude from APASS                  (13)
#30 49-50  (2)   I*2 millimag   V magnitude from APASS                  (13)
#31 51-52  (3)   I*2 millimag   g magnitude from APASS                  (13)
#32 53-54  (4)   I*2 millimag   r magnitude from APASS                  (13)
#33 55-56  (5)   I*2 millimag   i magnitude from APASS                  (13)
#34 57    apase  I*1 1/100 mag  error of B magnitude from APASS         (14)
#35 58     (2)   I*1 1/100 mag  error of V magnitude from APASS         (14)
#36 59     (3)   I*1 1/100 mag  error of g magnitude from APASS         (14)
#37 60     (4)   I*1 1/100 mag  error of r magnitude from APASS         (14)
#38 61     (5)   I*1 1/100 mag  error of i magnitude from APASS         (14)

            #######################
            # CATALOG MATCH FLAGS #
            #######################

#39 62    gcflg  I*1            Yale SPM g-flag*10  c-flag              (15)
#40 63-66 icf(1) I*4            FK6-Hipparcos-Tycho source flag         (16)
#41       icf(2) ..             AC2000       catalog match flag         (17)
#42       icf(3) ..             AGK2 Bonn    catalog match flag         (17)
#43       icf(4) ..             AKG2 Hamburg catalog match flag         (17)
#44       icf(5) ..             Zone Astrog. catalog match flag         (17)
#45       icf(6) ..             Black Birch  catalog match flag         (17)
#46       icf(7) ..             Lick Astrog. catalog match flag         (17)
#47       icf(8) ..             NPM  Lick    catalog match flag         (17)
#48       icf(9) ..             SPM  YSJ1    catalog match flag         (17)
#
#    Note (15):  The g-flag from the Yale San Juan first epoch Southern
#    Proper Motion data (YSJ1, SPM) has the following meaning:
#
#     0 = no info
#     1 = matched with 2MASS extended source list
#     2 = LEDA  galaxy
#     3 = known QSO
#
#    The c-flag from the Yale San Juan first epoch Southern
#    Proper Motion data (YSJ1, SPM) indicates which input catalog
#    has been used to identify stars for pipeline processing:
#
#     1 = Hipparcos
#     2 = Tycho2
#     3 = UCAC2
#     4 = 2MASS psc
#     5 = 2MASS xsc (extended sources, largely (but not all!) galaxies)
#     6 = LEDA  (confirmed galaxies, Paturel et al. 2005)
#     7 = QSO   (Veron-Cetty & Veron 2006)
#    Note (16, 17) binary data:  a single 4-byte integer is used to store
#    the 10 flags of "icf".  That 4-byte integer has the value:
#       icf = icf(1)*10^8 + icf(2)*10^7 + ...  + icf(8)*10 + icf(9)
#
#     Note (16):  The FK6-Hipparcos-Tycho-source-flag has the following meaning:
#            (= icf(1))
#     0 = not a Hip. or Tycho star
#     1 = Hipparcos 1997 version main catalog (not in UCAC4 data files)
#     2 = Hipparcos double star annex
#     3 = Tycho-2
#     4 = Tycho annex 1
#     5 = Tycho annex 2
#     6 = FK6 position and proper motion (instead of Hipparcos data)
#     7 = Hippparcos 2007 solution position and proper motion
#     8 = FK6      only PM substit. (not in UCAC4 data)
#     9 = Hipparcos 2007, only proper motion substituted
#
#     Note (17):  The catflg match flag is provided for major catalogs used
#     in the computation of the proper motions.  Each match is analyzed
#     for multiple matches of entries of the 1st catalog to 2nd catalog
#     entries, and the other way around.  Matches are also classified
#     by separation and difference in magnitude to arrive at a confidence
#     level group.  The flag has the following meaning:
#
#     0 = star not matched with this catalog
#     1 = unique-unique match,  not involving a double star
#     2 =  ... same, but involving a flagged double star
#     3 = multiple match but unique in high confidence level group, no double
#     4 =  ... same, but involving a flagged double star
#     5 = closest match, not involving a double, likely o.k.
#     6 =  ... same, but involving a flagged double star
#     7 = maybe o.k. smallest sep. match in both directions, no double
#     8 =  ... same, but involving a flagged double star
            star.cat_match = [int(x) for x in f'{parsed[39]:010d}']

            ###################
            # UCAC4 UNIQUE ID #
            ###################

#(43)51 69-72 rnm    I*4            unique star identification number       (20)
#    Note (20):  This unique star identification number is between 200001
#    and  321640 for Hipparcos stars, and between 1 and 9430 for non-
#    Hipparcos stars supplemented to the UCAC4 catalog (no CCD observ.).
#    For all other stars this unique star identification number is the
#    internal mean-position-file (MPOS) number + 1 million.
#    For both the Hipparcos and the supplement stars there is an entry
#    on the u4supl.dat file providing more information, including the
#    original Hipparcos star number.  Note, there are several thousand
#    cases where different UCAC4 stars link to the same Hipparcos star
#    number due to resolved binary stars with each component being a
#    separate star entry in UCAC4.
            star.unique_number = parsed[42]

            ###############################
            # UCAC2 IDENTIFICATION NUMBER #
            ###############################

#(44)52 73-74 zn2    I*2            zone number of UCAC2 (0 = no match)     (21)
#(45)53 75-78 rn2    I*4            running record number along UCAC2 zone  (21)

            if parsed[43] == 0:
                star.id_str_ucac2 = None
            else:
                star.id_str_ucac2 = f'UCAC2-{parsed[43]:03d}-{parsed[44]:06d}'

            ###############################
            # UCAC4 IDENTIFICATION NUMBER #
            ###############################

            star.id_str = f'UCAC4-{znum:03d}-{rec_num:06d}'

            ##################################################
            # COMPUTE SPECTRAL CLASS AND SURFACE TEMPERATURE #
            ##################################################

            if (star.johnson_mag_b is not None and
                    star.johnson_mag_v is not None):
                star.spectral_class = Star.sclass_from_bv(star.johnson_mag_b,
                                                          star.johnson_mag_v)

            if star.spectral_class is not None:
                star.temperature = Star.temperature_from_sclass(star.
                                                                spectral_class)

            if self.debug_level:
                print('ID', parsed[42], 'OK!')
                print(star)
            yield star

#############################################################################

    def _zone_filename(self, znum: int) -> FCPath:
        """Convert a UCAC4 zone number to an absolute pathspec."""

        return self._dirname / 'u4b' / f'z{znum:03d}'

    def _find_starting_ra(self,
                          fp: Any,
                          ra_min: float) -> int:
        """Efficiently find the first record >= RA_MIN."""

        if ra_min <= 0.:
            # No point in searching!
            return 0

        fp.seek(0, os.SEEK_END)
        file_size = fp.tell()
        num_rec = file_size // UCAC4_RECORD_SIZE
        assert num_rec * UCAC4_RECORD_SIZE == file_size

        lo = 0
        hi = num_rec-1
        while lo <= hi:
            mid = (lo+hi)//2
            fp.seek(mid*UCAC4_RECORD_SIZE, os.SEEK_SET)
            record = fp.read(UCAC4_RECORD_SIZE_RA)
            parsed = struct.unpack(UCAC4_FMT_RA, record)
            midval = parsed[0] * MAS_TO_RAD
            if midval < ra_min:
                lo = mid+1
            else:
                # An exact match is not good enough because more than one record
                # can have the same RA; keep looking for the first of them
                hi = mid-1

        # At this point lo is the first record >= ra_min
        fp.seek(lo*UCAC4_RECORD_SIZE, os.SEEK_SET)
        return lo
