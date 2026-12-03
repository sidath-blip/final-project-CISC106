"""
RestrictionMap - find where restriction enzymes cut a DNA sequence.

Conventions:
    - Numbers shown to the user are 1-based; Python indexes are 0-based.
    - A cut position of 4 means "cuts after base 4".
    - DNA is treated as linear.
"""

from dataclasses import dataclass
from drafter import *


# ---------------------------------------------------------------------------
# Site configuration
# ---------------------------------------------------------------------------

set_website_title("RestrictionMap | DNA Digest Explorer")
set_website_style("pico")
set_website_framed(False)
hide_debug_information()
set_site_information(
    author="Sidath",
    description=(
        "An educational DNA restriction-digest explorer that shows enzyme "
        "recognition sites, cut positions, and predicted fragments."
    ),
    sources=(
        "Restriction enzyme recognition sequences and cut positions were "
        "checked against New England Biolabs documentation."
    ),
    planning=[
        "planning/Copy of CS1 Final Project 0_ Pick a Problem (1).pdf",
        "planning/Copy of CS1 Final Project 1_ Design.docx",
    ],
    links=["https://github.com/sidath-blip/final-project-CISC106"],
)


# ---------------------------------------------------------------------------
# 1. Dataclasses
# ---------------------------------------------------------------------------

@dataclass
class RestrictionEnzyme:
    """One enzyme. cut_offset: where it cuts in the site (G^AATTC is 1)."""
    name: str
    recognition_sequence: str
    cut_offset: int
    description: str


@dataclass
class SavedAnalysis:
    """A finished analysis the user chose to keep on the Saved Analyses page."""
    sequence_name: str
    dna_sequence: str
    enzyme_names: list[str]
    cut_positions: list[int]
    fragment_lengths: list[int]


@dataclass
class State:
    """Everything the site remembers between pages."""
    sequence_name: str
    dna_sequence: str
    selected_enzymes: list[RestrictionEnzyme]
    cut_positions: list[int]
    fragment_lengths: list[int]
    saved_analyses: list[SavedAnalysis]


def empty_state() -> State:
    """Return a brand-new State with nothing entered yet."""
    return State("", "", [], [], [], [])


def clear_results(state: State) -> State:
    """Forget the last analysis (used whenever the sequence changes)."""
    state.selected_enzymes = []
    state.cut_positions = []
    state.fragment_lengths = []
    return state


# ---------------------------------------------------------------------------
# 2. Data
# ---------------------------------------------------------------------------

DNA_BASES = "ATGC"
WHITESPACE = " \t\n\r"
DIGITS = "0123456789"
MAP_WIDTH = 60
PREVIEW_LENGTH = 60
ENZYME_TABLE_HEADER = ["Enzyme", "Site", "Sites found", "Site starts at base",
                       "Cuts after base"]
FRAGMENT_TABLE_HEADER = ["Fragment", "From base", "To base", "Length (bp)"]
COMPARE_TABLE_HEADER = ["Enzyme", "Site", "Cuts", "Fragments",
                        "Smallest (bp)", "Largest (bp)"]

# Kinds of cut, in the order shown on the enzyme page.
FIVE_PRIME = "Sticky ends with a 5' overhang"
THREE_PRIME = "Sticky ends with a 3' overhang"
BLUNT = "Blunt ends (straight cut)"
END_TYPES = [FIVE_PRIME, THREE_PRIME, BLUNT]

# Site colors.
DARK_TEAL = "#0f5f5b"
TEAL = "#0f766e"
LIGHT_TEAL = "#e6fffb"
ERROR_RED = "#b91c1c"


# All sites are palindromic, so searching the top strand finds every site.
def get_enzyme_catalog() -> list[RestrictionEnzyme]:
    """Return every enzyme the user can pick from, in display order."""
    return [
        RestrictionEnzyme("EcoRI", "GAATTC", 1,
                          "G^AATTC. Leaves a 4-base 5' overhang (sticky)."),
        RestrictionEnzyme("BamHI", "GGATCC", 1,
                          "G^GATCC. Leaves a 4-base 5' overhang (sticky)."),
        RestrictionEnzyme("HindIII", "AAGCTT", 1,
                          "A^AGCTT. Leaves a 4-base 5' overhang (sticky)."),
        RestrictionEnzyme("XbaI", "TCTAGA", 1,
                          "T^CTAGA. Leaves a 4-base 5' overhang (sticky)."),
        RestrictionEnzyme("SalI", "GTCGAC", 1,
                          "G^TCGAC. Leaves a 4-base 5' overhang (sticky)."),
        RestrictionEnzyme("XhoI", "CTCGAG", 1,
                          "C^TCGAG. Leaves a 4-base 5' overhang (sticky)."),
        RestrictionEnzyme("PstI", "CTGCAG", 5,
                          "CTGCA^G. Leaves a 4-base 3' overhang."),
        RestrictionEnzyme("KpnI", "GGTACC", 5,
                          "GGTAC^C. Leaves a 4-base 3' overhang."),
        RestrictionEnzyme("SacI", "GAGCTC", 5,
                          "GAGCT^C. Leaves a 4-base 3' overhang."),
        RestrictionEnzyme("SphI", "GCATGC", 5,
                          "GCATG^C. Leaves a 4-base 3' overhang."),
        RestrictionEnzyme("SmaI", "CCCGGG", 3,
                          "CCC^GGG. Cuts straight across (blunt end)."),
        RestrictionEnzyme("EcoRV", "GATATC", 3,
                          "GAT^ATC. Cuts straight across (blunt end)."),
        RestrictionEnzyme("NotI", "GCGGCCGC", 2,
                          "GC^GGCCGC. 8-base site, so it cuts rarely."),
    ]


def get_sample_sequences() -> dict[str, str]:
    """Return the Sequence Library samples as {sample name: DNA sequence}."""
    return {
        # EcoRI cuts after bases 4 and 12.
        "Design doc example": "ATGGAATTCCGGAATTC",
        # pUC19 multiple cloning site: 10 enzyme sites.
        "pUC19 polylinker": "GAATTCGAGCTCGGTACCCGGGGATCCTCTAGAGTCGACCTGCAGG"
                            + "CATGCAAGCTT",
        "No-sites example": "ATATATATTTTTAAAAACCCCATATGGGTTTAAA",
    }


def get_sample_descriptions() -> dict[str, str]:
    """Return a one-line 'why try this' note for each sample sequence."""
    return {
        "Design doc example": "Short and simple. Try EcoRI: it cuts twice.",
        "pUC19 polylinker": "A real cloning site packed with 10 different "
                            + "enzyme sites. Try ticking several enzymes.",
        "No-sites example": "No catalog enzyme cuts this one. Shows what an "
                            + "uncut result looks like.",
    }


# ---------------------------------------------------------------------------
# 3. Analysis helper functions (no Drafter, so they can be tested on their own)
# ---------------------------------------------------------------------------

def get_enzyme_names_of(enzymes: list[RestrictionEnzyme]) -> list[str]:
    """Return the name of each enzyme in the list, in the same order."""
    names = []
    for enzyme in enzymes:
        names.append(enzyme.name)
    return names


def get_enzyme_names() -> list[str]:
    """Return the name of every enzyme in the catalog."""
    return get_enzyme_names_of(get_enzyme_catalog())


def get_enzymes_by_names(names: list[str]) -> list[RestrictionEnzyme]:
    """Return the catalog enzymes whose names are in `names` (catalog order)."""
    chosen = []
    for enzyme in get_enzyme_catalog():
        if enzyme.name in names:
            chosen.append(enzyme)
    return chosen


def get_end_type(enzyme: RestrictionEnzyme) -> str:
    """Cut in the middle = blunt, before it = 5' overhang, after = 3'."""
    site_length = len(enzyme.recognition_sequence)
    if enzyme.cut_offset * 2 == site_length:
        return BLUNT
    if enzyme.cut_offset * 2 < site_length:
        return FIVE_PRIME
    return THREE_PRIME


def get_shortest_site_length() -> int:
    """Return the length of the shortest recognition site in the catalog."""
    catalog = get_enzyme_catalog()
    shortest = len(catalog[0].recognition_sequence)
    for enzyme in catalog:
        if len(enzyme.recognition_sequence) < shortest:
            shortest = len(enzyme.recognition_sequence)
    return shortest


def join_with_commas(words: list[str]) -> str:
    """Join words into one string, separated by a comma and a space."""
    text = ""
    for i in range(len(words)):
        if i > 0:
            text = text + ", "
        text = text + words[i]
    return text


def numbers_to_text(numbers: list[int]) -> str:
    """Turn a list of numbers into one comma-separated string."""
    words = []
    for number in numbers:
        words.append(str(number))
    return join_with_commas(words)


def to_one_based_text(zero_based_positions: list[int]) -> str:
    """Turn 0-based string indexes into comma-separated 1-based positions."""
    one_based = []
    for position in zero_based_positions:
        one_based.append(position + 1)
    return numbers_to_text(one_based)


def plural(count: int, word: str) -> str:
    """Return e.g. '1 site' or '3 sites' (adds an 's' unless count is 1)."""
    if count == 1:
        return "1 " + word
    return str(count) + " " + word + "s"


def describe_sequence(sequence_name: str, dna_sequence: str) -> str:
    """Return a short label like 'Demo (17 bp)'."""
    return sequence_name + " (" + str(len(dna_sequence)) + " bp)"


def sequence_preview(dna_sequence: str) -> str:
    """Return the first PREVIEW_LENGTH bases, with '...' if there are more."""
    if len(dna_sequence) <= PREVIEW_LENGTH:
        return dna_sequence
    return dna_sequence[:PREVIEW_LENGTH] + "..."


def cut_pattern(enzyme: RestrictionEnzyme) -> str:
    """Return the site with ^ where it is cut, e.g. 'G^AATTC'."""
    site = enzyme.recognition_sequence
    return site[:enzyme.cut_offset] + "^" + site[enzyme.cut_offset:]


def describe_enzyme_choice(enzyme: RestrictionEnzyme, dna: str) -> str:
    """Return a short checkbox label, e.g. 'EcoRI: G^AATTC (2 sites)'."""
    site_count = len(find_site_starts(dna, enzyme.recognition_sequence))
    if site_count == 0:
        found = "no sites"
    else:
        found = plural(site_count, "site")
    return enzyme.name + ": " + cut_pattern(enzyme) + " (" + found + ")"


def remove_fasta_headers(raw_text: str) -> str:
    """Drop FASTA title lines (lines starting with '>')."""
    kept = ""
    for line in raw_text.split("\n"):
        stripped = line.strip()
        if len(stripped) == 0 or stripped[0] != ">":
            kept = kept + line + "\n"
    return kept


def clean_sequence(raw_text: str) -> str:
    """Remove spaces, tabs and line breaks, and convert to uppercase."""
    cleaned = ""
    for character in raw_text:
        if character not in WHITESPACE:
            cleaned = cleaned + character.upper()
    return cleaned


def find_invalid_characters(sequence: str) -> list[str]:
    """Return each character that is not A, T, G or C (each listed once)."""
    invalid = []
    for character in sequence:
        if character not in DNA_BASES and character not in invalid:
            invalid.append(character)
    return invalid


def invalid_character_hints(invalid: list[str]) -> list[str]:
    """Return a specific tip for common mistakes found in the sequence."""
    hints = []
    if "U" in invalid:
        hints.append("U is an RNA base. For DNA, replace every U with T.")
    if "N" in invalid:
        hints.append("N means an unknown base. This tool needs every base "
                     + "to be known, so remove or replace the Ns.")
    has_digit = False
    for character in invalid:
        if character in DIGITS:
            has_digit = True
    if has_digit:
        hints.append("Numbers (like the position labels in GenBank files) "
                     + "must be removed. Paste only the letters.")
    return hints


def is_valid_dna(sequence: str) -> bool:
    """A valid sequence is non-empty and contains only A, T, G and C."""
    return len(sequence) > 0 and len(find_invalid_characters(sequence)) == 0


def find_site_starts(dna: str, recognition_sequence: str) -> list[int]:
    """Return the 0-based start of every match, overlapping ones included."""
    starts = []
    site_length = len(recognition_sequence)
    for i in range(len(dna) - site_length + 1):
        if dna[i:i + site_length] == recognition_sequence:
            starts.append(i)
    return starts


def find_cut_positions(dna: str, enzyme: RestrictionEnzyme) -> list[int]:
    """Return where one enzyme cuts: each site start plus its cut offset."""
    cuts = []
    for start in find_site_starts(dna, enzyme.recognition_sequence):
        cuts.append(start + enzyme.cut_offset)
    return cuts


def combine_cut_positions(dna: str,
                          enzymes: list[RestrictionEnzyme]) -> list[int]:
    """Return the cuts from all the enzymes together, sorted, no repeats."""
    all_cuts = []
    for enzyme in enzymes:
        for cut in find_cut_positions(dna, enzyme):
            if cut not in all_cuts:
                all_cuts.append(cut)
    return sorted(all_cuts)


def calculate_fragment_lengths(sequence_length: int,
                               cut_positions: list[int]) -> list[int]:
    """Return fragment lengths from left to right (n cuts -> n + 1 pieces)."""
    fragments = []
    previous_cut = 0
    for cut in cut_positions:
        fragments.append(cut - previous_cut)
        previous_cut = cut
    fragments.append(sequence_length - previous_cut)
    return fragments


def draw_restriction_map(sequence_length: int, cut_positions: list[int],
                         width: int) -> str:
    """Return a scaled text map `width` long: '-' is DNA, '|' is a cut."""
    cut_columns = []
    if sequence_length > 0:
        for cut in cut_positions:
            column = cut * width // sequence_length
            if column >= width:
                column = width - 1
            cut_columns.append(column)
    map_text = ""
    for column in range(width):
        if column in cut_columns:
            map_text = map_text + "|"
        else:
            map_text = map_text + "-"
    return map_text


def make_map_text(sequence_length: int, cut_positions: list[int]) -> str:
    """Return the restriction map with base 1 and the last base labeled."""
    return ("1 " + draw_restriction_map(sequence_length, cut_positions,
                                        MAP_WIDTH)
            + " " + str(sequence_length))


def make_results_summary(cut_count: int, fragment_count: int,
                         sequence_length: int) -> str:
    """Return the one-sentence answer shown at the top of the results."""
    if cut_count == 0:
        return ("No cuts: the selected enzymes leave the " + str(sequence_length)
                + " bp sequence in one piece.")
    return (plural(cut_count, "cut") + " in " + str(sequence_length)
            + " bp, giving " + plural(fragment_count, "fragment") + ".")


def make_enzyme_row(dna: str, enzyme: RestrictionEnzyme) -> list[str]:
    """Return one results-table row: where this enzyme's sites and cuts are."""
    starts = find_site_starts(dna, enzyme.recognition_sequence)
    if len(starts) == 0:
        return [enzyme.name, enzyme.recognition_sequence, "0", "no sites", "-"]
    return [enzyme.name, enzyme.recognition_sequence, str(len(starts)),
            to_one_based_text(starts),
            numbers_to_text(find_cut_positions(dna, enzyme))]


def make_enzyme_rows(dna: str,
                     enzymes: list[RestrictionEnzyme]) -> list[list[str]]:
    """Return one results-table row per enzyme (called on State's list)."""
    rows = []
    for enzyme in enzymes:
        rows.append(make_enzyme_row(dna, enzyme))
    return rows


def make_fragment_rows(fragment_lengths: list[int]) -> list[list[str]]:
    """Return one row per fragment: its number, first base, last base, size."""
    rows = []
    start_base = 1
    for i in range(len(fragment_lengths)):
        end_base = start_base + fragment_lengths[i] - 1
        rows.append([str(i + 1), str(start_base), str(end_base),
                     str(fragment_lengths[i])])
        start_base = end_base + 1
    return rows


def fragment_check_message(fragment_lengths: list[int],
                           sequence_length: int) -> str:
    """Check that the fragments add back up to the whole sequence."""
    total = sum(fragment_lengths)
    if total == sequence_length:
        return "Check passed: fragments add up to " + str(total) + " bp."
    return ("Warning: fragments add up to " + str(total)
            + " bp, but the sequence is " + str(sequence_length) + " bp.")


def make_comparison_row(dna: str, enzyme: RestrictionEnzyme) -> list[str]:
    """Return one comparison-table row: cuts and smallest/largest fragment."""
    cuts = find_cut_positions(dna, enzyme)
    fragments = calculate_fragment_lengths(len(dna), cuts)
    return [enzyme.name, enzyme.recognition_sequence, str(len(cuts)),
            str(len(fragments)), str(min(fragments)), str(max(fragments))]


def compare_cut_counts(first_name: str, first_cuts: int,
                       second_name: str, second_cuts: int) -> str:
    """Return a plain-English sentence saying which enzyme cuts more."""
    if first_cuts == second_cuts:
        return ("Both enzymes cut " + plural(first_cuts, "time")
                + ", so they give the same number of fragments.")
    if first_cuts > second_cuts:
        more_name = first_name
        more_cuts = first_cuts
        fewer_cuts = second_cuts
    else:
        more_name = second_name
        more_cuts = second_cuts
        fewer_cuts = first_cuts
    return (more_name + " cuts more often (" + str(more_cuts) + " vs "
            + str(fewer_cuts) + "), so it makes more, smaller fragments.")


def describe_saved_analysis(saved: SavedAnalysis, number: int) -> str:
    """Return the one-line summary shown on the Saved Analyses page."""
    return ("#" + str(number) + " "
            + describe_sequence(saved.sequence_name, saved.dna_sequence)
            + ", enzymes: " + join_with_commas(saved.enzyme_names)
            + ", fragments (bp): " + numbers_to_text(saved.fragment_lengths))


# --- Helper tests ------------------------------------------------------------

DEMO_DNA = "ATGGAATTCCGGAATTC"

assert_equal(empty_state(), State("", "", [], [], [], []))

assert_equal(clear_results(State("Demo", DEMO_DNA,
                                 get_enzymes_by_names(["EcoRI"]), [4, 12],
                                 [4, 8, 5], [])),
             State("Demo", DEMO_DNA, [], [], [], []))

assert_equal(get_enzyme_names()[0], "EcoRI")
assert_equal(len(get_enzyme_names()), 13)
assert_equal(get_enzyme_names_of([]), [])
assert_equal(get_enzyme_names_of(get_enzymes_by_names(["SmaI", "BamHI"])),
             ["BamHI", "SmaI"])
assert_equal(get_enzymes_by_names([]), [])
assert_equal(get_enzymes_by_names(["NotARealEnzyme"]), [])

assert_equal(get_end_type(get_enzymes_by_names(["EcoRI"])[0]), FIVE_PRIME)
assert_equal(get_end_type(get_enzymes_by_names(["PstI"])[0]), THREE_PRIME)
assert_equal(get_end_type(get_enzymes_by_names(["SmaI"])[0]), BLUNT)
assert_equal(get_end_type(get_enzymes_by_names(["NotI"])[0]), FIVE_PRIME)
assert_equal(get_shortest_site_length(), 6)

assert_equal(join_with_commas([]), "")
assert_equal(join_with_commas(["EcoRI"]), "EcoRI")
assert_equal(join_with_commas(["EcoRI", "BamHI"]), "EcoRI, BamHI")
assert_equal(numbers_to_text([4, 8, 5]), "4, 8, 5")
assert_equal(numbers_to_text([]), "")
assert_equal(to_one_based_text([3, 11]), "4, 12")
assert_equal(plural(1, "site"), "1 site")
assert_equal(plural(0, "site"), "0 sites")
assert_equal(plural(3, "cut"), "3 cuts")
assert_equal(describe_sequence("Demo", DEMO_DNA), "Demo (17 bp)")
assert_equal(sequence_preview("ATGC"), "ATGC")
assert_equal(sequence_preview("A" * 61), "A" * 60 + "...")
assert_equal(cut_pattern(get_enzymes_by_names(["EcoRI"])[0]), "G^AATTC")
assert_equal(cut_pattern(get_enzymes_by_names(["NotI"])[0]), "GC^GGCCGC")
assert_equal(describe_enzyme_choice(get_enzymes_by_names(["EcoRI"])[0],
                                    DEMO_DNA), "EcoRI: G^AATTC (2 sites)")
assert_equal(describe_enzyme_choice(get_enzymes_by_names(["SmaI"])[0],
                                    DEMO_DNA), "SmaI: CCC^GGG (no sites)")

assert_equal(clean_sequence(remove_fasta_headers(">my gene\nATGC\nGG")),
             "ATGCGG")
assert_equal(clean_sequence(remove_fasta_headers("ATGC")), "ATGC")
assert_equal(clean_sequence(remove_fasta_headers(">only a title")), "")
assert_equal(clean_sequence("at gc\nAA\t"), "ATGCAA")
assert_equal(clean_sequence(""), "")
assert_equal(find_invalid_characters("ATGC"), [])
assert_equal(find_invalid_characters("ATGXNX"), ["X", "N"])
assert_equal(invalid_character_hints(["X"]), [])
assert_equal(invalid_character_hints(["U"]),
             ["U is an RNA base. For DNA, replace every U with T."])
assert_equal(invalid_character_hints(["1", "0"]),
             ["Numbers (like the position labels in GenBank files) must be "
              + "removed. Paste only the letters."])
assert_equal(is_valid_dna("ATGC"), True)
assert_equal(is_valid_dna(""), False)
assert_equal(is_valid_dna("ATGU"), False)

assert_equal(find_site_starts(DEMO_DNA, "GAATTC"), [3, 11])
assert_equal(find_site_starts("ATGC", "GAATTC"), [])
assert_equal(find_site_starts("AAAA", "AA"), [0, 1, 2])
assert_equal(find_site_starts("GAATTC", "GAATTC"), [0])

assert_equal(find_cut_positions(DEMO_DNA, get_enzymes_by_names(["EcoRI"])[0]),
             [4, 12])
assert_equal(find_cut_positions("AACTGCAGTT",
                                get_enzymes_by_names(["PstI"])[0]), [7])

assert_equal(combine_cut_positions("GGATCCAAGAATTC",
                                   get_enzymes_by_names(["EcoRI", "BamHI"])),
             [1, 9])
assert_equal(combine_cut_positions("ATGC", get_enzyme_catalog()), [])
assert_equal(combine_cut_positions(
    get_sample_sequences()["No-sites example"], get_enzyme_catalog()), [])
assert_equal(len(combine_cut_positions(
    get_sample_sequences()["pUC19 polylinker"], get_enzyme_catalog())), 10)

assert_equal(calculate_fragment_lengths(1000, [200, 700]), [200, 500, 300])
assert_equal(calculate_fragment_lengths(17, [4, 12]), [4, 8, 5])
assert_equal(calculate_fragment_lengths(10, []), [10])

assert_equal(draw_restriction_map(10, [5], 10), "-----|----")
assert_equal(draw_restriction_map(20, [], 5), "-----")
# Cuts closer than one column share a '|'.
assert_equal(draw_restriction_map(10, [2, 3], 5), "-|---")
# Empty sequence must not divide by zero.
assert_equal(draw_restriction_map(0, [], 5), "-----")
assert_equal(make_map_text(17, [4, 12]),
             "1 --------------|---------------------------|"
             + "----------------- 17")

assert_equal(make_results_summary(2, 3, 17),
             "2 cuts in 17 bp, giving 3 fragments.")
assert_equal(make_results_summary(1, 2, 10),
             "1 cut in 10 bp, giving 2 fragments.")
assert_equal(make_results_summary(0, 1, 17),
             "No cuts: the selected enzymes leave the 17 bp sequence in one "
             + "piece.")

assert_equal(make_enzyme_row(DEMO_DNA, get_enzymes_by_names(["EcoRI"])[0]),
             ["EcoRI", "GAATTC", "2", "4, 12", "4, 12"])
assert_equal(make_enzyme_row(DEMO_DNA, get_enzymes_by_names(["BamHI"])[0]),
             ["BamHI", "GGATCC", "0", "no sites", "-"])
assert_equal(make_enzyme_rows(DEMO_DNA, []), [])
assert_equal(make_enzyme_rows(DEMO_DNA,
                              get_enzymes_by_names(["EcoRI", "BamHI"])),
             [["EcoRI", "GAATTC", "2", "4, 12", "4, 12"],
              ["BamHI", "GGATCC", "0", "no sites", "-"]])

assert_equal(make_fragment_rows([4, 8, 5]),
             [["1", "1", "4", "4"], ["2", "5", "12", "8"],
              ["3", "13", "17", "5"]])
assert_equal(make_fragment_rows([17]), [["1", "1", "17", "17"]])

assert_equal(fragment_check_message([4, 8, 5], 17),
             "Check passed: fragments add up to 17 bp.")
assert_equal(fragment_check_message([4, 8], 17),
             "Warning: fragments add up to 12 bp, but the sequence is 17 bp.")

assert_equal(make_comparison_row(DEMO_DNA,
                                 get_enzymes_by_names(["EcoRI"])[0]),
             ["EcoRI", "GAATTC", "2", "3", "4", "8"])
assert_equal(make_comparison_row(DEMO_DNA,
                                 get_enzymes_by_names(["BamHI"])[0]),
             ["BamHI", "GGATCC", "0", "1", "17", "17"])

assert_equal(compare_cut_counts("EcoRI", 2, "BamHI", 0),
             "EcoRI cuts more often (2 vs 0), so it makes more, smaller "
             + "fragments.")
assert_equal(compare_cut_counts("BamHI", 0, "EcoRI", 2),
             "EcoRI cuts more often (2 vs 0), so it makes more, smaller "
             + "fragments.")
assert_equal(compare_cut_counts("SmaI", 1, "XbaI", 1),
             "Both enzymes cut 1 time, so they give the same number of "
             + "fragments.")

assert_equal(describe_saved_analysis(
    SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5]), 1),
    "#1 Demo (17 bp), enzymes: EcoRI, fragments (bp): 4, 8, 5")


# ---------------------------------------------------------------------------
# 4. Page-building helpers
# ---------------------------------------------------------------------------
# Shared styles for titles, buttons and messages.

def page_title(text: str) -> Header:
    """The big title at the top of a page."""
    return Header(text, style_color=DARK_TEAL)


def section_title(text: str) -> Header:
    """A smaller heading that starts a new part of a page."""
    return Header(text, 3, style_color=TEAL, style_margin_top="1.5rem")


def step_text(step_number: int, instruction: str) -> Text:
    """Bold 'Step X of 3: ...' line, so users always know where they are."""
    return Text("Step " + str(step_number) + " of 3: " + instruction,
                style_font_weight="700", style_color=TEAL)


def error_text(message: str) -> Text:
    """A red, bold message for something the user needs to fix."""
    return Text(message, style_color=ERROR_RED, style_font_weight="700")


def primary_button(text: str, route) -> Button:
    """Filled teal button for the main next step on a page."""
    return Button(text, route, style_background_color=TEAL,
                  style_border_color=TEAL, style_color="white",
                  style_font_weight="700", style_margin_right="0.5rem")


def secondary_button(text: str, route) -> Button:
    """Light outlined button for every other choice on a page."""
    return Button(text, route, style_background_color=LIGHT_TEAL,
                  style_border_color=TEAL, style_color=DARK_TEAL,
                  style_margin_right="0.5rem")


def map_box(map_text: str) -> PreformattedText:
    """Fixed-width box, so every '-' and '|' in the map is the same width."""
    return PreformattedText(map_text, style_background_color="#ecfdf5",
                            style_border="1px solid #99f6e4",
                            style_border_radius="8px", style_padding="1rem")


def saved_analysis_buttons(number: int, position: int) -> Row:
    """The Reopen and Delete buttons for one saved analysis, side by side."""
    return Row(
        Button("Reopen #" + str(number), reopen_analysis,
               [Argument("position", position)],
               style_background_color=LIGHT_TEAL, style_border_color=TEAL,
               style_color=DARK_TEAL, style_margin_right="0.5rem"),
        Button("Delete #" + str(number), delete_analysis,
               [Argument("position", position)],
               style_background_color="white",
               style_border_color=ERROR_RED, style_color=ERROR_RED))


def enzyme_cell(enzyme: RestrictionEnzyme, state: State) -> Row:
    """One checkbox and its label; flex 1 makes all three columns equal."""
    # Ticked boxes arrive at analysis_page as one list[str].
    return Row(RelatedCheckBox("enzyme_names", enzyme.name,
                               enzyme in state.selected_enzymes),
               Text(describe_enzyme_choice(enzyme, state.dna_sequence),
                    style_margin_left="0.5rem"),
               style_flex="1")


def make_enzyme_grid(enzymes: list[RestrictionEnzyme],
                     state: State) -> list[Row]:
    """Lay the enzymes out three per row; empty cells fill the last row."""
    rows = []
    for i in range(0, len(enzymes), 3):
        cells = []
        for j in range(i, i + 3):
            if j < len(enzymes):
                cells.append(enzyme_cell(enzymes[j], state))
            else:
                cells.append(Text("", style_flex="1"))
        rows.append(Row(cells[0], cells[1], cells[2],
                        style_margin_bottom="0.5rem"))
    return rows


def no_sequence_page(state: State, what_needs_it: str) -> Page:
    """Page shown when a sequence is needed but none has been entered yet."""
    return Page(state, [
        page_title("First, add a DNA sequence"),
        "You need a DNA sequence before you can " + what_needs_it + ".",
        Row(primary_button("Enter my own sequence", sequence_input_page),
            secondary_button("Try a sample sequence", sequence_library_page),
            secondary_button("Home", index)),
    ])


def comparison_form(state: State, first_enzyme: str, second_enzyme: str,
                    message: str) -> Page:
    """The comparison form; a non-empty message is shown in red."""
    names = get_enzyme_names()
    content = [
        page_title("Compare two enzymes"),
        "See which of two enzymes cuts your sequence more, and how big the "
        + "pieces would be.",
        "Sequence: " + describe_sequence(state.sequence_name,
                                         state.dna_sequence),
    ]
    if message != "":
        content.append(error_text(message))
    content.append(Row(
        Text("First enzyme:", style_margin_right="0.5rem"),
        SelectBox("first_enzyme", names, first_enzyme,
                  style_margin_right="1.5rem"),
        Text("Second enzyme:", style_margin_right="0.5rem"),
        SelectBox("second_enzyme", names, second_enzyme)))
    content.append(primary_button("Compare", compare_results_page))
    return Page(state, content)


# ---------------------------------------------------------------------------
# 5. Routes
# ---------------------------------------------------------------------------

@route
def index(state: State) -> Page:
    """Home page. (Drafter requires the first page to be named `index`.)"""
    return Page(state, [
        Header("RestrictionMap", style_color=DARK_TEAL, style_font_size="3rem",
               style_margin_bottom="0.2rem"),
        "Find where restriction enzymes cut a DNA sequence and what "
        + "fragments they make.",
        section_title("How it works"),
        NumberedList([
            "Enter a DNA sequence, or try one of our samples.",
            "Tick the restriction enzymes you want to use.",
            "See where each one cuts and the fragments you get.",
        ]),
        Row(primary_button("Start a new analysis", sequence_input_page),
            secondary_button("Try a sample sequence", sequence_library_page)),
        section_title("New to restriction enzymes?"),
        "A restriction enzyme is a protein that cuts DNA wherever it finds "
        + "one short pattern of bases, called its recognition site. "
        + "Biologists use these cuts to check, copy and build DNA, so it "
        + "helps to know in advance where an enzyme will cut.",
        section_title("More tools"),
        Row(secondary_button("Compare two enzymes", comparison_page),
            secondary_button("Saved analyses ("
                             + str(len(state.saved_analyses)) + ")",
                             saved_analyses_page),
            secondary_button("About this tool", about_page)),
    ])


@route
def sequence_input_page(state: State) -> Page:
    """Form for naming and pasting a DNA sequence (one button only)."""
    return Page(state, [
        page_title("Start a DNA digest analysis"),
        step_text(1, "name your sample and paste a linear DNA sequence."),
        Text("Sequence name", style_font_weight="700"),
        TextBox("sequence_name", state.sequence_name,
                placeholder="Example: pUC19 fragment"),
        Text("DNA sequence", style_font_weight="700"),
        "Use A, T, G and C only. Spaces, line breaks and a FASTA title "
        + "line starting with > are ignored.",
        TextArea("dna_sequence", state.dna_sequence, rows=9,
                 placeholder="Paste a DNA sequence here"),
        primary_button("Check sequence", validate_sequence_page),
    ])


@route
def validate_sequence_page(state: State, sequence_name: str,
                           dna_sequence: str) -> Page:
    """Clean and check the submitted sequence, then save it to State."""
    state.sequence_name = sequence_name.strip()
    if state.sequence_name == "":
        state.sequence_name = "Untitled sequence"
    state.dna_sequence = clean_sequence(remove_fasta_headers(dna_sequence))
    clear_results(state)

    if state.dna_sequence == "":
        return Page(state, [
            page_title("Sequence is empty"),
            error_text("Paste or type a DNA sequence, or try a sample one."),
            Row(primary_button("Back to sequence input", sequence_input_page),
                secondary_button("Try a sample sequence",
                                 sequence_library_page),
                secondary_button("Home", index)),
        ])

    invalid = find_invalid_characters(state.dna_sequence)
    if len(invalid) > 0:
        content = [
            page_title("Sequence has invalid characters"),
            error_text("Only A, T, G and C are allowed. Found: "
                       + join_with_commas(invalid)),
        ]
        for hint in invalid_character_hints(invalid):
            content.append(hint)
        content.append(Row(primary_button("Fix sequence", sequence_input_page),
                           secondary_button("Home", index)))
        return Page(state, content)

    content = [
        page_title("Sequence looks good"),
        describe_sequence(state.sequence_name, state.dna_sequence),
        map_box(sequence_preview(state.dna_sequence)),
    ]
    if len(state.dna_sequence) < get_shortest_site_length():
        content.append(error_text(
            "Note: this sequence is shorter than every recognition site ("
            + str(get_shortest_site_length()) + " bp), so no enzyme can cut "
            + "it."))
    content.append(Row(
        primary_button("Next: choose enzymes", enzyme_selection_page),
        secondary_button("Edit sequence", sequence_input_page),
        secondary_button("Home", index)))
    return Page(state, content)


@route
def sequence_library_page(state: State) -> Page:
    """List the built-in sample sequences, each with a Use button."""
    samples = get_sample_sequences()
    descriptions = get_sample_descriptions()
    content = [
        page_title("Sample sequences"),
        "Not sure what to paste? Pick a sample to load it into Step 1.",
    ]
    for sample_name in samples:
        content.append(section_title(describe_sequence(sample_name,
                                                       samples[sample_name])))
        content.append(descriptions[sample_name])
        content.append(Button("Use " + sample_name, load_sample,
                              [Argument("sample_name", sample_name)],
                              style_background_color=LIGHT_TEAL,
                              style_border_color=TEAL, style_color=DARK_TEAL))
    content.append(HorizontalRule())
    content.append(Row(
        secondary_button("Enter my own sequence", sequence_input_page),
        secondary_button("Home", index)))
    return Page(state, content)


@route
def load_sample(state: State, sample_name: str) -> Page:
    """Copy a sample into State, then show the input page to check it."""
    samples = get_sample_sequences()
    if sample_name in samples:
        state.sequence_name = sample_name
        state.dna_sequence = samples[sample_name]
        clear_results(state)
    return sequence_input_page(state)


@route
def enzyme_selection_page(state: State) -> Page:
    """Show every enzyme, grouped by end type, with a checkbox each."""
    if not is_valid_dna(state.dna_sequence):
        return no_sequence_page(state, "choose enzymes")

    content = [
        page_title("Choose restriction enzymes"),
        step_text(2, "tick one or more enzymes, then click Analyze."),
        "Sequence: " + describe_sequence(state.sequence_name,
                                         state.dna_sequence),
        "Ticking several enzymes models cutting with all of them at once. "
        + "^ marks the cut, and (brackets) show how often each one cuts "
        + "your sequence.",
    ]
    for end_type in END_TYPES:
        content.append(section_title(end_type))
        group = []
        for enzyme in get_enzyme_catalog():
            if get_end_type(enzyme) == end_type:
                group.append(enzyme)
        for row in make_enzyme_grid(group, state):
            content.append(row)
    content.append(primary_button("Analyze digest", analysis_page))
    return Page(state, content)


@route
def analysis_page(state: State, enzyme_names: list[str]) -> Page:
    """Run the digest for the ticked enzymes and store the results."""
    if not is_valid_dna(state.dna_sequence):
        return no_sequence_page(state, "run an analysis")

    chosen = get_enzymes_by_names(enzyme_names)
    if len(chosen) == 0:
        return Page(state, [
            page_title("No enzymes selected"),
            error_text("Please tick at least one enzyme."),
            Row(primary_button("Back to enzymes", enzyme_selection_page),
                secondary_button("Edit sequence", sequence_input_page),
                secondary_button("Home", index)),
        ])

    state.selected_enzymes = chosen
    state.cut_positions = combine_cut_positions(state.dna_sequence, chosen)
    state.fragment_lengths = calculate_fragment_lengths(
        len(state.dna_sequence), state.cut_positions)
    return results_page(state)


@route
def results_page(state: State) -> Page:
    """Show a summary, each enzyme's sites, the fragments and the text map."""
    if len(state.selected_enzymes) == 0:
        return Page(state, [
            page_title("No results yet"),
            "No analysis has been run yet.",
            Row(primary_button("Choose enzymes", enzyme_selection_page),
                secondary_button("Home", index)),
        ])

    sequence_length = len(state.dna_sequence)
    content = [
        page_title("Digest results: " + state.sequence_name),
        step_text(3, "see where the enzymes cut and the pieces they make."),
        Text(make_results_summary(len(state.cut_positions),
                                  len(state.fragment_lengths),
                                  sequence_length),
             style_font_size="1.25rem"),
        section_title("Where each enzyme cuts"),
        Table(make_enzyme_rows(state.dna_sequence, state.selected_enzymes),
              header=ENZYME_TABLE_HEADER),
        "Bases are numbered from 1. \"Cuts after base 4\" means the cut "
        + "falls between bases 4 and 5.",
    ]

    if len(state.cut_positions) > 0:
        content.append(section_title("Predicted fragments"))
        content.append(Table(make_fragment_rows(state.fragment_lengths),
                             header=FRAGMENT_TABLE_HEADER))
        content.append(fragment_check_message(state.fragment_lengths,
                                              sequence_length))

    content.append(section_title("Restriction map"))
    content.append("Each - is DNA and each | is a cut, drawn to scale from "
                   + "base 1 to base " + str(sequence_length) + ".")
    content.append(map_box(make_map_text(sequence_length,
                                         state.cut_positions)))
    content.append(Row(
        primary_button("Save this analysis", save_analysis),
        secondary_button("Change enzymes", enzyme_selection_page),
        secondary_button("Compare two enzymes", comparison_page),
        secondary_button("New sequence", sequence_input_page),
        secondary_button("Home", index)))
    return Page(state, content)


@route
def comparison_page(state: State) -> Page:
    """Two dropdowns for picking the enzymes to compare."""
    if not is_valid_dna(state.dna_sequence):
        return no_sequence_page(state, "compare enzymes")
    names = get_enzyme_names()
    return comparison_form(state, names[0], names[1], "")


@route
def compare_results_page(state: State, first_enzyme: str,
                         second_enzyme: str) -> Page:
    """Side-by-side table: number of cuts and smallest/largest fragment."""
    if not is_valid_dna(state.dna_sequence):
        return no_sequence_page(state, "compare enzymes")

    if first_enzyme == second_enzyme:
        return comparison_form(state, first_enzyme, second_enzyme,
                               "You picked " + first_enzyme + " twice. "
                               + "Choose two different enzymes.")

    first_list = get_enzymes_by_names([first_enzyme])
    second_list = get_enzymes_by_names([second_enzyme])
    if len(first_list) == 0 or len(second_list) == 0:
        names = get_enzyme_names()
        return comparison_form(state, names[0], names[1],
                               "Please pick both enzymes from the lists.")

    # Rows follow the order the user picked.
    first = first_list[0]
    second = second_list[0]
    rows = [make_comparison_row(state.dna_sequence, first),
            make_comparison_row(state.dna_sequence, second)]
    first_cuts = len(find_cut_positions(state.dna_sequence, first))
    second_cuts = len(find_cut_positions(state.dna_sequence, second))

    return Page(state, [
        page_title("Comparison: " + first_enzyme + " vs " + second_enzyme),
        "Sequence: " + describe_sequence(state.sequence_name,
                                         state.dna_sequence),
        Text(compare_cut_counts(first_enzyme, first_cuts,
                                second_enzyme, second_cuts),
             style_font_size="1.25rem"),
        Table(rows, header=COMPARE_TABLE_HEADER),
        Row(primary_button("Compare two others", comparison_page),
            secondary_button("Choose enzymes for a digest",
                             enzyme_selection_page),
            secondary_button("Home", index)),
    ])


@route
def save_analysis(state: State) -> Page:
    """Save the current results to the history, unless already saved."""
    if len(state.selected_enzymes) > 0:
        new_save = SavedAnalysis(state.sequence_name, state.dna_sequence,
                                 get_enzyme_names_of(state.selected_enzymes),
                                 state.cut_positions, state.fragment_lengths)
        if new_save not in state.saved_analyses:
            state.saved_analyses.append(new_save)
    return saved_analyses_page(state)


@route
def saved_analyses_page(state: State) -> Page:
    """List every saved analysis with Reopen and Delete buttons."""
    content = [page_title("Saved analyses")]
    if len(state.saved_analyses) == 0:
        content.append("Nothing saved yet. Run an analysis and click "
                       + "\"Save this analysis\" on the results page.")
        content.append(Row(primary_button("Start a new analysis",
                                          sequence_input_page),
                           secondary_button("Home", index)))
        return Page(state, content)

    for position in range(len(state.saved_analyses)):
        number = position + 1
        content.append(describe_saved_analysis(state.saved_analyses[position],
                                               number))
        content.append(saved_analysis_buttons(number, position))
    content.append(HorizontalRule())
    content.append(Row(secondary_button("Start a new analysis",
                                        sequence_input_page),
                       secondary_button("Home", index)))
    return Page(state, content)


@route
def reopen_analysis(state: State, position: int) -> Page:
    """Load a saved analysis back into State and show its results."""
    if position >= 0 and position < len(state.saved_analyses):
        saved = state.saved_analyses[position]
        state.sequence_name = saved.sequence_name
        state.dna_sequence = saved.dna_sequence
        state.selected_enzymes = get_enzymes_by_names(saved.enzyme_names)
        state.cut_positions = saved.cut_positions
        state.fragment_lengths = saved.fragment_lengths
        return results_page(state)
    return saved_analyses_page(state)


@route
def delete_analysis(state: State, position: int) -> Page:
    """Remove one saved analysis from the history."""
    if position >= 0 and position < len(state.saved_analyses):
        state.saved_analyses.pop(position)
    return saved_analyses_page(state)


@route
def about_page(state: State) -> Page:
    """Explain what the tool does, how to read it, and what it can't do."""
    return Page(state, [
        page_title("About RestrictionMap"),
        "RestrictionMap shows the reasoning behind a restriction digest: "
        + "where each enzyme recognizes the DNA, where it cuts, and how the "
        + "fragment lengths add back up to the full sequence.",
        section_title("Words used on this site"),
        BulletedList([
            "Recognition site: the short pattern an enzyme looks for.",
            "Cut: where the enzyme breaks the DNA. ^ marks it in a site, "
            + "e.g. G^AATTC.",
            "Fragment: a piece of DNA left between two cuts (or an end).",
            "bp (base pairs): the unit for DNA length.",
            "Sticky vs blunt ends: a staggered cut leaves short single-"
            + "stranded overhangs; a straight cut leaves flat ends.",
        ]),
        section_title("What it does not model"),
        BulletedList([
            "Circular DNA such as whole plasmids (sequences are linear here).",
            "Non-palindromic enzymes, or sites with ambiguous bases like N.",
            "Methylation that blocks cutting, buffers, or partial digests.",
            "Whether small fragments would actually be visible on a gel.",
        ]),
        Row(primary_button("Start a new analysis", sequence_input_page),
            secondary_button("Home", index)),
    ])


# ---------------------------------------------------------------------------
# 6. Unit tests for every route
# ---------------------------------------------------------------------------

# page-building helpers
assert_equal(page_title("Hi"), Header("Hi", style_color=DARK_TEAL))
assert_equal(section_title("Hi"), Header("Hi", 3, style_color=TEAL,
                                         style_margin_top="1.5rem"))
assert_equal(step_text(1, "do it."),
             Text("Step 1 of 3: do it.", style_font_weight="700",
                  style_color=TEAL))
assert_equal(error_text("Oops"),
             Text("Oops", style_color=ERROR_RED, style_font_weight="700"))
assert_equal(primary_button("Go", index),
             Button("Go", index, style_background_color=TEAL,
                    style_border_color=TEAL, style_color="white",
                    style_font_weight="700", style_margin_right="0.5rem"))
assert_equal(secondary_button("Go", index),
             Button("Go", index, style_background_color=LIGHT_TEAL,
                    style_border_color=TEAL, style_color=DARK_TEAL,
                    style_margin_right="0.5rem"))
assert_equal(no_sequence_page(empty_state(), "compare enzymes"),
             Page(empty_state(), [
                 page_title("First, add a DNA sequence"),
                 "You need a DNA sequence before you can compare enzymes.",
                 Row(primary_button("Enter my own sequence",
                                    sequence_input_page),
                     secondary_button("Try a sample sequence",
                                      sequence_library_page),
                     secondary_button("Home", index)),
             ]))

# index
assert_equal(index(empty_state()), Page(empty_state(), [
    Header("RestrictionMap", style_color=DARK_TEAL, style_font_size="3rem",
           style_margin_bottom="0.2rem"),
    "Find where restriction enzymes cut a DNA sequence and what "
    + "fragments they make.",
    section_title("How it works"),
    NumberedList([
        "Enter a DNA sequence, or try one of our samples.",
        "Tick the restriction enzymes you want to use.",
        "See where each one cuts and the fragments you get.",
    ]),
    Row(primary_button("Start a new analysis", sequence_input_page),
        secondary_button("Try a sample sequence", sequence_library_page)),
    section_title("New to restriction enzymes?"),
    "A restriction enzyme is a protein that cuts DNA wherever it finds "
    + "one short pattern of bases, called its recognition site. "
    + "Biologists use these cuts to check, copy and build DNA, so it "
    + "helps to know in advance where an enzyme will cut.",
    section_title("More tools"),
    Row(secondary_button("Compare two enzymes", comparison_page),
        secondary_button("Saved analyses (0)", saved_analyses_page),
        secondary_button("About this tool", about_page)),
]))

# sequence_input_page
assert_equal(
    sequence_input_page(State("Demo", DEMO_DNA, [], [], [], [])),
    Page(State("Demo", DEMO_DNA, [], [], [], []), [
        page_title("Start a DNA digest analysis"),
        step_text(1, "name your sample and paste a linear DNA sequence."),
        Text("Sequence name", style_font_weight="700"),
        TextBox("sequence_name", "Demo",
                placeholder="Example: pUC19 fragment"),
        Text("DNA sequence", style_font_weight="700"),
        "Use A, T, G and C only. Spaces, line breaks and a FASTA title "
        + "line starting with > are ignored.",
        TextArea("dna_sequence", DEMO_DNA, rows=9,
                 placeholder="Paste a DNA sequence here"),
        primary_button("Check sequence", validate_sequence_page),
    ]))

# validate_sequence_page: valid, FASTA, too short, empty, and invalid input
assert_equal(
    validate_sequence_page(empty_state(), " Demo ", "atgg aattc\ncggaattc"),
    Page(State("Demo", DEMO_DNA, [], [], [], []), [
        page_title("Sequence looks good"),
        "Demo (17 bp)",
        map_box(DEMO_DNA),
        Row(primary_button("Next: choose enzymes", enzyme_selection_page),
            secondary_button("Edit sequence", sequence_input_page),
            secondary_button("Home", index)),
    ]))
assert_equal(
    validate_sequence_page(empty_state(), "Demo", ">demo gene\nATGGAATTC\n"
                           + "CGGAATTC"),
    validate_sequence_page(empty_state(), "Demo", DEMO_DNA))
assert_equal(
    validate_sequence_page(empty_state(), "Tiny", "ATGC"),
    Page(State("Tiny", "ATGC", [], [], [], []), [
        page_title("Sequence looks good"),
        "Tiny (4 bp)",
        map_box("ATGC"),
        error_text("Note: this sequence is shorter than every recognition "
                   + "site (6 bp), so no enzyme can cut it."),
        Row(primary_button("Next: choose enzymes", enzyme_selection_page),
            secondary_button("Edit sequence", sequence_input_page),
            secondary_button("Home", index)),
    ]))
assert_equal(
    validate_sequence_page(empty_state(), "", "  "),
    Page(State("Untitled sequence", "", [], [], [], []), [
        page_title("Sequence is empty"),
        error_text("Paste or type a DNA sequence, or try a sample one."),
        Row(primary_button("Back to sequence input", sequence_input_page),
            secondary_button("Try a sample sequence", sequence_library_page),
            secondary_button("Home", index)),
    ]))
assert_equal(
    validate_sequence_page(empty_state(), "Bad", "ATGXNX"),
    Page(State("Bad", "ATGXNX", [], [], [], []), [
        page_title("Sequence has invalid characters"),
        error_text("Only A, T, G and C are allowed. Found: X, N"),
        "N means an unknown base. This tool needs every base to be known, "
        + "so remove or replace the Ns.",
        Row(primary_button("Fix sequence", sequence_input_page),
            secondary_button("Home", index)),
    ]))

# sequence_library_page
assert_equal(sequence_library_page(empty_state()), Page(empty_state(), [
    page_title("Sample sequences"),
    "Not sure what to paste? Pick a sample to load it into Step 1.",
    section_title("Design doc example (17 bp)"),
    "Short and simple. Try EcoRI: it cuts twice.",
    Button("Use Design doc example", load_sample,
           [Argument("sample_name", "Design doc example")],
           style_background_color=LIGHT_TEAL, style_border_color=TEAL,
           style_color=DARK_TEAL),
    section_title("pUC19 polylinker (57 bp)"),
    "A real cloning site packed with 10 different enzyme sites. Try "
    + "ticking several enzymes.",
    Button("Use pUC19 polylinker", load_sample,
           [Argument("sample_name", "pUC19 polylinker")],
           style_background_color=LIGHT_TEAL, style_border_color=TEAL,
           style_color=DARK_TEAL),
    section_title("No-sites example (34 bp)"),
    "No catalog enzyme cuts this one. Shows what an uncut result looks like.",
    Button("Use No-sites example", load_sample,
           [Argument("sample_name", "No-sites example")],
           style_background_color=LIGHT_TEAL, style_border_color=TEAL,
           style_color=DARK_TEAL),
    HorizontalRule(),
    Row(secondary_button("Enter my own sequence", sequence_input_page),
        secondary_button("Home", index)),
]))

# load_sample: a real sample, and an unknown name (State unchanged)
assert_equal(
    load_sample(empty_state(), "Design doc example"),
    sequence_input_page(
        State("Design doc example", DEMO_DNA, [], [], [], [])))
assert_equal(load_sample(empty_state(), "Nope"),
             sequence_input_page(empty_state()))

# enzyme_selection_page
assert_equal(enzyme_selection_page(empty_state()),
             no_sequence_page(empty_state(), "choose enzymes"))
SELECTION_CONTENT = enzyme_selection_page(
    State("Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]), [4, 12],
          [4, 8, 5], [])).content
DEMO_STATE = State("Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]),
                   [4, 12], [4, 8, 5], [])
assert_equal(enzyme_cell(get_enzymes_by_names(["EcoRI"])[0], DEMO_STATE),
             Row(RelatedCheckBox("enzyme_names", "EcoRI", True),
                 Text("EcoRI: G^AATTC (2 sites)", style_margin_left="0.5rem"),
                 style_flex="1"))
assert_equal(make_enzyme_grid([], DEMO_STATE), [])
# 4 enzymes -> a full row of 3, then 1 enzyme and 2 empty cells
FOUR = get_enzymes_by_names(["PstI", "KpnI", "SacI", "SphI"])
assert_equal(make_enzyme_grid(FOUR, DEMO_STATE), [
    Row(enzyme_cell(FOUR[0], DEMO_STATE), enzyme_cell(FOUR[1], DEMO_STATE),
        enzyme_cell(FOUR[2], DEMO_STATE), style_margin_bottom="0.5rem"),
    Row(enzyme_cell(FOUR[3], DEMO_STATE), Text("", style_flex="1"),
        Text("", style_flex="1"), style_margin_bottom="0.5rem"),
])
SELECTION_CONTENT = enzyme_selection_page(DEMO_STATE).content
assert_equal(SELECTION_CONTENT[4], section_title(FIVE_PRIME))
# 7 sticky-5' enzymes -> 3 rows; 4 sticky-3' -> 2 rows; 2 blunt -> 1 row
assert_equal(SELECTION_CONTENT[8], section_title(THREE_PRIME))
assert_equal(SELECTION_CONTENT[11], section_title(BLUNT))
# 4 intro items + 3 headings + 6 rows + 1 button
assert_equal(len(SELECTION_CONTENT), 14)
assert_equal(SELECTION_CONTENT[13],
             primary_button("Analyze digest", analysis_page))

# results_page: no analysis yet, enzymes that cut, and enzymes that don't
assert_equal(results_page(State("Demo", DEMO_DNA, [], [], [], [])),
             Page(State("Demo", DEMO_DNA, [], [], [], []), [
                 page_title("No results yet"),
                 "No analysis has been run yet.",
                 Row(primary_button("Choose enzymes", enzyme_selection_page),
                     secondary_button("Home", index)),
             ]))
assert_equal(
    results_page(State("Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]),
                       [4, 12], [4, 8, 5], [])),
    Page(State("Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]),
               [4, 12], [4, 8, 5], []), [
        page_title("Digest results: Demo"),
        step_text(3, "see where the enzymes cut and the pieces they make."),
        Text("2 cuts in 17 bp, giving 3 fragments.",
             style_font_size="1.25rem"),
        section_title("Where each enzyme cuts"),
        Table([["EcoRI", "GAATTC", "2", "4, 12", "4, 12"]],
              header=ENZYME_TABLE_HEADER),
        "Bases are numbered from 1. \"Cuts after base 4\" means the cut "
        + "falls between bases 4 and 5.",
        section_title("Predicted fragments"),
        Table([["1", "1", "4", "4"], ["2", "5", "12", "8"],
               ["3", "13", "17", "5"]], header=FRAGMENT_TABLE_HEADER),
        "Check passed: fragments add up to 17 bp.",
        section_title("Restriction map"),
        "Each - is DNA and each | is a cut, drawn to scale from base 1 to "
        + "base 17.",
        map_box("1 --------------|---------------------------|"
                + "----------------- 17"),
        Row(primary_button("Save this analysis", save_analysis),
            secondary_button("Change enzymes", enzyme_selection_page),
            secondary_button("Compare two enzymes", comparison_page),
            secondary_button("New sequence", sequence_input_page),
            secondary_button("Home", index)),
    ]))
assert_equal(
    results_page(State("Demo", DEMO_DNA, get_enzymes_by_names(["BamHI"]),
                       [], [17], [])),
    Page(State("Demo", DEMO_DNA, get_enzymes_by_names(["BamHI"]),
               [], [17], []), [
        page_title("Digest results: Demo"),
        step_text(3, "see where the enzymes cut and the pieces they make."),
        Text("No cuts: the selected enzymes leave the 17 bp sequence in one "
             + "piece.", style_font_size="1.25rem"),
        section_title("Where each enzyme cuts"),
        Table([["BamHI", "GGATCC", "0", "no sites", "-"]],
              header=ENZYME_TABLE_HEADER),
        "Bases are numbered from 1. \"Cuts after base 4\" means the cut "
        + "falls between bases 4 and 5.",
        section_title("Restriction map"),
        "Each - is DNA and each | is a cut, drawn to scale from base 1 to "
        + "base 17.",
        map_box("1 ------------------------------"
                + "------------------------------ 17"),
        Row(primary_button("Save this analysis", save_analysis),
            secondary_button("Change enzymes", enzyme_selection_page),
            secondary_button("Compare two enzymes", comparison_page),
            secondary_button("New sequence", sequence_input_page),
            secondary_button("Home", index)),
    ]))

# analysis_page: no sequence, nothing ticked, then EcoRI ticked
assert_equal(analysis_page(empty_state(), ["EcoRI"]),
             no_sequence_page(empty_state(), "run an analysis"))
assert_equal(
    analysis_page(State("Demo", DEMO_DNA, [], [], [], []), []),
    Page(State("Demo", DEMO_DNA, [], [], [], []), [
        page_title("No enzymes selected"),
        error_text("Please tick at least one enzyme."),
        Row(primary_button("Back to enzymes", enzyme_selection_page),
            secondary_button("Edit sequence", sequence_input_page),
            secondary_button("Home", index)),
    ]))
assert_equal(
    analysis_page(State("Demo", DEMO_DNA, [], [], [], []), ["EcoRI"]),
    results_page(State("Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]),
                       [4, 12], [4, 8, 5], [])))

# comparison_page: blocked without a sequence, then the two dropdowns
assert_equal(comparison_page(empty_state()),
             no_sequence_page(empty_state(), "compare enzymes"))
assert_equal(
    comparison_page(State("Demo", DEMO_DNA, [], [], [], [])),
    Page(State("Demo", DEMO_DNA, [], [], [], []), [
        page_title("Compare two enzymes"),
        "See which of two enzymes cuts your sequence more, and how big the "
        + "pieces would be.",
        "Sequence: Demo (17 bp)",
        Row(Text("First enzyme:", style_margin_right="0.5rem"),
            SelectBox("first_enzyme", get_enzyme_names(), "EcoRI",
                      style_margin_right="1.5rem"),
            Text("Second enzyme:", style_margin_right="0.5rem"),
            SelectBox("second_enzyme", get_enzyme_names(), "BamHI")),
        primary_button("Compare", compare_results_page),
    ]))

# compare_results_page
assert_equal(
    compare_results_page(State("Demo", DEMO_DNA, [], [], [], []),
                         "EcoRI", "EcoRI"),
    Page(State("Demo", DEMO_DNA, [], [], [], []), [
        page_title("Compare two enzymes"),
        "See which of two enzymes cuts your sequence more, and how big the "
        + "pieces would be.",
        "Sequence: Demo (17 bp)",
        error_text("You picked EcoRI twice. Choose two different enzymes."),
        Row(Text("First enzyme:", style_margin_right="0.5rem"),
            SelectBox("first_enzyme", get_enzyme_names(), "EcoRI",
                      style_margin_right="1.5rem"),
            Text("Second enzyme:", style_margin_right="0.5rem"),
            SelectBox("second_enzyme", get_enzyme_names(), "EcoRI")),
        primary_button("Compare", compare_results_page),
    ]))
assert_equal(
    compare_results_page(State("Demo", DEMO_DNA, [], [], [], []),
                         "EcoRI", "Fake"),
    comparison_form(State("Demo", DEMO_DNA, [], [], [], []), "EcoRI",
                    "BamHI", "Please pick both enzymes from the lists."))
assert_equal(compare_results_page(empty_state(), "EcoRI", "BamHI"),
             no_sequence_page(empty_state(), "compare enzymes"))
assert_equal(
    compare_results_page(State("Demo", DEMO_DNA, [], [], [], []),
                         "EcoRI", "BamHI"),
    Page(State("Demo", DEMO_DNA, [], [], [], []), [
        page_title("Comparison: EcoRI vs BamHI"),
        "Sequence: Demo (17 bp)",
        Text("EcoRI cuts more often (2 vs 0), so it makes more, smaller "
             + "fragments.", style_font_size="1.25rem"),
        Table([["EcoRI", "GAATTC", "2", "3", "4", "8"],
               ["BamHI", "GGATCC", "0", "1", "17", "17"]],
              header=COMPARE_TABLE_HEADER),
        Row(primary_button("Compare two others", comparison_page),
            secondary_button("Choose enzymes for a digest",
                             enzyme_selection_page),
            secondary_button("Home", index)),
    ]))
# Rows follow the order the user picked, not catalog order.
assert_equal(
    compare_results_page(State("Demo", DEMO_DNA, [], [], [], []),
                         "BamHI", "EcoRI").content[3],
    Table([["BamHI", "GGATCC", "0", "1", "17", "17"],
           ["EcoRI", "GAATTC", "2", "3", "4", "8"]],
          header=COMPARE_TABLE_HEADER))

# saved_analyses_page: empty, then one saved analysis
assert_equal(saved_analyses_page(empty_state()), Page(empty_state(), [
    page_title("Saved analyses"),
    "Nothing saved yet. Run an analysis and click \"Save this analysis\" on "
    + "the results page.",
    Row(primary_button("Start a new analysis", sequence_input_page),
        secondary_button("Home", index)),
]))
assert_equal(saved_analysis_buttons(1, 0), Row(
    Button("Reopen #1", reopen_analysis, [Argument("position", 0)],
           style_background_color=LIGHT_TEAL, style_border_color=TEAL,
           style_color=DARK_TEAL, style_margin_right="0.5rem"),
    Button("Delete #1", delete_analysis, [Argument("position", 0)],
           style_background_color="white", style_border_color=ERROR_RED,
           style_color=ERROR_RED)))
assert_equal(
    saved_analyses_page(State("", "", [], [], [], [
        SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])])),
    Page(State("", "", [], [], [], [
        SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])]), [
        page_title("Saved analyses"),
        "#1 Demo (17 bp), enzymes: EcoRI, fragments (bp): 4, 8, 5",
        saved_analysis_buttons(1, 0),
        HorizontalRule(),
        Row(secondary_button("Start a new analysis", sequence_input_page),
            secondary_button("Home", index)),
    ]))

# save_analysis: saves once, and saving the same thing again adds nothing
assert_equal(
    save_analysis(State("Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]),
                        [4, 12], [4, 8, 5], [])),
    saved_analyses_page(State(
        "Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]), [4, 12], [4, 8, 5],
        [SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])])))
assert_equal(
    save_analysis(State(
        "Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]), [4, 12], [4, 8, 5],
        [SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])])),
    saved_analyses_page(State(
        "Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]), [4, 12], [4, 8, 5],
        [SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])])))

# reopen_analysis: a saved analysis comes back as its results page
assert_equal(
    reopen_analysis(State("", "", [], [], [], [
        SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])]), 0),
    results_page(State(
        "Demo", DEMO_DNA, get_enzymes_by_names(["EcoRI"]), [4, 12], [4, 8, 5],
        [SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])])))
assert_equal(reopen_analysis(empty_state(), 3),
             saved_analyses_page(empty_state()))

# delete_analysis: a real position, and one that doesn't exist
assert_equal(
    delete_analysis(State("", "", [], [], [], [
        SavedAnalysis("Demo", DEMO_DNA, ["EcoRI"], [4, 12], [4, 8, 5])]), 0),
    saved_analyses_page(empty_state()))
assert_equal(delete_analysis(empty_state(), 5),
             saved_analyses_page(empty_state()))

# about_page
assert_equal(about_page(empty_state()), Page(empty_state(), [
    page_title("About RestrictionMap"),
    "RestrictionMap shows the reasoning behind a restriction digest: "
    + "where each enzyme recognizes the DNA, where it cuts, and how the "
    + "fragment lengths add back up to the full sequence.",
    section_title("Words used on this site"),
    BulletedList([
        "Recognition site: the short pattern an enzyme looks for.",
        "Cut: where the enzyme breaks the DNA. ^ marks it in a site, "
        + "e.g. G^AATTC.",
        "Fragment: a piece of DNA left between two cuts (or an end).",
        "bp (base pairs): the unit for DNA length.",
        "Sticky vs blunt ends: a staggered cut leaves short single-"
        + "stranded overhangs; a straight cut leaves flat ends.",
    ]),
    section_title("What it does not model"),
    BulletedList([
        "Circular DNA such as whole plasmids (sequences are linear here).",
        "Non-palindromic enzymes, or sites with ambiguous bases like N.",
        "Methylation that blocks cutting, buffers, or partial digests.",
        "Whether small fragments would actually be visible on a gel.",
    ]),
    Row(primary_button("Start a new analysis", sequence_input_page),
        secondary_button("Home", index)),
]))


# ---------------------------------------------------------------------------
# 7. Start the site
# ---------------------------------------------------------------------------

start_server(empty_state())
