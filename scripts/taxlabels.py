"""Family label from SILVA taxonomy strings (same rule as fam_label() in da_helpers.R): the family placeholder
"uncultured" occurs in many unrelated lineages and is labelled with the lowest named higher rank,
e.g. "Gaiellales (uncultured family)"; all other families keep their SILVA name; missing families get `missing`."""
import re

def fam_label(t, missing="Unassigned"):
    m = re.search(r"f__([^;]+)", t)
    if not m:
        return missing
    f = m.group(1).strip()
    if f != "uncultured":
        return f
    up = [re.sub(r"^[a-z]__", "", r.strip()) for r in t[:m.start()].split(";")]
    up = [r for r in up if r and r != "uncultured"]
    return f"{up[-1]} (uncultured family)"
