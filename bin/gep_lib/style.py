"""Report colours: the UCL colour scheme and palettes with no repeated colours."""
from __future__ import annotations

from typing import Dict, Iterable

import seaborn as sb

# palette maths shared with the QC cluster plots and our paper notebooks: bin/ucl_palette.py (bin/ is on sys.path)
from ucl_palette import projection_palette, store_palette, ucl_palette  # noqa: F401

# --- UCL colour scheme ------------------------------------------------------------------------------------------
# Core
DARKPUR = '#361a54'
BRIGHTPUR = '#993bff'
MIDPUR = '#ba82ff'
# Supporting
LIGHTPUR = '#ddbdff'
PALEPUR = '#eedeff'
HERITAGEBLU = '#30d6ff'
# Graph colours, dark
DARKBLU = '#002ea6'
DARKORA = '#781c1c'
DARKFUS = '#9e1a54'
DARKTEA = '#005e5c'
# Graph colours, mid
BLU = '#5487ff'
ORA = '#E36C2A'
FUS = '#ED367D'
TEA = '#57b444'

# Ordered so that neighbours in the list are easy to tell apart
UCL_BASE = [BRIGHTPUR, ORA, TEA, BLU, FUS, HERITAGEBLU, DARKPUR, DARKORA, DARKTEA, DARKBLU, DARKFUS, MIDPUR, LIGHTPUR]


def categorical_palette(categories: Iterable[str]) -> Dict[str, str]:
    """Map each category to a different UCL-derived colour (same input order gives the same colours)."""
    categories = list(categories)
    return dict(zip(categories, ucl_palette(len(categories)), strict=True))


def age_palette(categories: Iterable[str]) -> Dict[str, str]:
    """The notebook's age colours: seaborn's 'husl' palette with one colour per age (categories in age order)."""
    categories = list(categories)
    return dict(zip(categories, sb.color_palette('husl', len(categories)).as_hex(), strict=True))


DEEPPUR = '#1c0b30'          # darker than DARKPUR, so the top of the ramp stands out from it
EMBEDDING_LOW = '#e6e5e9'    # zero on embeddings: light grey, so the outline of the data stays visible on white
RAMP = [LIGHTPUR, MIDPUR, BRIGHTPUR, DARKPUR, DEEPPUR]

