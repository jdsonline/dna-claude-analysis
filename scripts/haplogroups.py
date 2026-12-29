"""Call broad Y-chromosome and mitochondrial haplogroups from raw genotypes.

A haplogroup is called only when its derived allele is present and no typed
ancestor contradicts it. Alleles are on the plus strand, positions are GRCh37.
Y definitions follow the ISOGG tree, mitochondrial ones PhyloTree build 17.
"""

# name: (parent, [(marker, position, ancestral, derived), ...], description)
Y_TREE = {
    "CT": (None, [("M168", 14813991, "C", "T")], "Все линии вне древнейших африканских A и B"),
    "DE": ("CT", [("M145", 21717208, "C", "T")], "Предок линий D и E"),
    "D": ("DE", [("M174", 14954280, "T", "C")], "Восточная и Центральная Азия"),
    "E": ("DE", [("M96", 21778998, "C", "G")], "Африка, Средиземноморье"),
    "E1b1a": ("E", [("V38", 6818291, "C", "T"), ("M2", 14096577, "A", "G")], "Африка южнее Сахары"),
    "E1b1b": ("E", [("M215", 15467824, "A", "G")], "Северная и Восточная Африка, Средиземноморье"),
    "C": ("CT", [("M130", 2734854, "C", "T")], "Азия, Океания, Северная Америка"),
    "F": ("CT", [("M89", 21917313, "C", "T")], "Предок большинства линий Евразии"),
    "G": ("F", [("M201", 15027529, "G", "T")], "Кавказ, Ближний Восток, Европа"),
    "H": ("F", [("M69", 21894058, "T", "C")], "Южная Азия"),
    "I": ("F", [("M170", 14847792, "A", "C")], "Европа"),
    "I1": ("I", [("M253", 15022707, "C", "T")], "Скандинавия, Северная Европа"),
    "I2": ("I", [("M438", 16638804, "A", "G")], "Балканы, Европа"),
    "J": ("F", [("M304", 22749853, "A", "C")], "Ближний Восток, Средиземноморье"),
    "J1": ("J", [("M267", 22741818, "T", "G")], "Ближний Восток, Аравия, Кавказ"),
    "J2": ("J", [("M172", 14969634, "T", "G")], "Средиземноморье, Ближний Восток"),
    "K": ("F", [("M9", 21730257, "C", "G")], "Предок линий L, T, N, O, Q, R"),
    "L": ("K", [("M20", 21733454, "A", "G")], "Южная Азия"),
    "T": ("K", [("M184", 14898163, "G", "A")], "Ближний Восток, Восточная Африка"),
    "N": ("K", [("M231", 15469724, "G", "A")], "Северная Евразия"),
    "O": ("K", [("P186", 7568568, "C", "A"), ("P191", 15415115, "A", "G")], "Восточная и Юго-Восточная Азия"),
    "O2": ("O", [("M122", 21764674, "A", "G")], "Восточная Азия"),
    "Q": ("K", [("M242", 15018582, "C", "T")], "Сибирь, коренные народы Америки"),
    "R": ("K", [("M207", 15581983, "A", "G")], "Евразия"),
    "R2": ("R", [("M479", 20834667, "C", "T"), ("M124", 21764501, "G", "A")], "Южная Азия"),
    "R1": ("R", [("M173", 15026424, "A", "C")], "Европа, Западная и Южная Азия"),
    "R1a": ("R1", [("M420", 23473201, "T", "A"), ("M198", 15030752, "C", "T")],
            "Восточная Европа, Центральная и Южная Азия"),
    "R1b": ("R1", [("M343", 2887824, "C", "A")], "Европа, Западная Азия, Африка"),
    "R1b-M269": ("R1b", [("M269", 22739367, "T", "C")], "Западная Европа"),
    "R1b-L51": ("R1b-M269", [("L51", 8502236, "G", "A")], "Западная Европа"),
    "R1b-P310": ("R1b-L51", [("P310", 18907236, "A", "C")], "Западная Европа"),
    "R1b-U106": ("R1b-P310", [("U106", 8796078, "C", "T")],
                 "Побережье Северного моря: Нидерланды, Германия, Англия, Скандинавия"),
    "R1b-P312": ("R1b-P310", [("P312", 22157311, "C", "A")], "Западная Европа"),
    "R1b-L21": ("R1b-P312", [("L21", 15654428, "C", "G")], "Ирландия, Великобритания, Бретань"),
    "R1b-U152": ("R1b-P312", [("U152", 15333149, "C", "T")], "Италия, Альпы, Франция"),
}

MT_TREE = {
    "M": (None, [("489C", 489, "T", "C"), ("10400T", 10400, "C", "T")], "Азия"),
    "N": (None, [("8701A", 8701, "G", "A"), ("9540T", 9540, "C", "T"), ("10873T", 10873, "C", "T")],
          "Предок большинства линий Западной Евразии"),
    "A": ("N", [("4824G", 4824, "A", "G"), ("8794T", 8794, "C", "T")], "Восточная Азия, коренные народы Америки"),
    "I": ("N", [("10034C", 10034, "T", "C")], "Европа, Ближний Восток"),
    "W": ("N", [("8994A", 8994, "G", "A"), ("11947G", 11947, "A", "G")], "Европа, Западная и Южная Азия"),
    "X": ("N", [("6221C", 6221, "T", "C"), ("14470C", 14470, "T", "C")], "Евразия, Северная Америка"),
    "R": ("N", [("12705C", 12705, "T", "C")], "Евразия; предок большинства европейских линий"),
    "F": ("R", [("6392C", 6392, "T", "C"), ("10310A", 10310, "G", "A")], "Восточная и Юго-Восточная Азия"),
    "U": ("R", [("12308G", 12308, "A", "G"), ("12372A", 12372, "G", "A")], "Европа, Западная Азия, Северная Африка"),
    "K": ("U", [("10550G", 10550, "A", "G"), ("11299C", 11299, "T", "C")], "Европа, Ближний Восток"),
    "JT": ("R", [("11251G", 11251, "A", "G"), ("15452A", 15452, "C", "A")], "Предок линий J и T"),
    "J": ("JT", [("12612G", 12612, "A", "G"), ("13708A", 13708, "G", "A")], "Европа, Ближний Восток"),
    "T": ("JT", [("13368A", 13368, "G", "A"), ("14905A", 14905, "G", "A")], "Европа, Ближний Восток"),
    "R0": ("R", [("11719G", 11719, "A", "G")], "Западная Евразия"),
    "HV": ("R0", [("14766C", 14766, "T", "C")], "Западная Евразия"),
    "V": ("HV", [("4580A", 4580, "G", "A")], "Европа"),
    "H": ("HV", [("2706A", 2706, "G", "A"), ("7028C", 7028, "T", "C")], "Самая частая линия Европы"),
    "H1": ("H", [("3010A", 3010, "G", "A")], "Европа, особенно западная; Северная Африка"),
}


def _alleles_by_position(genome, chromosome):
    """Map position -> allele, skipping no-calls, indels and mixed calls."""
    alleles = {}
    for data in genome.values():
        if data['chromosome'] == chromosome:
            bases = set(data['genotype'])
            if len(bases) == 1 and bases <= set('ACGT'):
                alleles[int(data['position'])] = bases.pop()
    return alleles


def _call(tree, alleles):
    states = {}
    for name, (_, markers, _) in tree.items():
        seen = [(alleles.get(pos), anc, der) for _, pos, anc, der in markers]
        derived = sum(a == der for a, _, der in seen)
        ancestral = sum(a == anc for a, anc, _ in seen)
        states[name] = 1 if derived > ancestral else -1 if ancestral else 0

    best = []
    best_score = 0
    for name in tree:
        path = [name]
        while tree[path[0]][0]:
            path.insert(0, tree[path[0]][0])
        score = sum(states[n] for n in path)
        if states[name] == 1 and all(states[n] >= 0 for n in path) and score > best_score:
            best, best_score = path, score

    if not best:
        return None
    evidence = [marker for n in best for marker, pos, _, der in tree[n][1] if alleles.get(pos) == der]
    return {'haplogroup': best[-1], 'path': best, 'description': tree[best[-1]][2], 'evidence': evidence}


def call_y_haplogroup(genome):
    """Return the deepest supported Y haplogroup, or None."""
    return _call(Y_TREE, _alleles_by_position(genome, 'Y'))


def call_mt_haplogroup(genome):
    """Return the deepest supported mitochondrial haplogroup, or None."""
    return _call(MT_TREE, _alleles_by_position(genome, 'MT'))
