#!/usr/bin/env python3
"""
Ancestry Analysis Script
Analyzes ancestry-related genetic markers from 23andMe data
"""

import os
from datetime import datetime

from genome_path import find_genome_file
from haplogroups import call_mt_haplogroup, call_y_haplogroup

# Paths
BASE_PATH = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GENOME_FILE = find_genome_file(BASE_PATH)
REPORTS_PATH = f"{BASE_PATH}/reports"

# =============================================================================
# SNP DATABASE - Ancestry markers
# =============================================================================

ANCESTRY_SNPS = {
    "pigmentation": {
        "name": "Пигментация (происхождение)",
        "snps": {
            "rs1426654": {
                "gene": "SLC24A5",
                "description": "Светлая кожа (Европа)",
                "interpretation": {
                    "AA": ("european", "Европейский вариант - светлая кожа"),
                    "AG": ("mixed", "Смешанный"),
                    "GG": ("ancestral", "Предковый вариант - тёмная кожа"),
                }
            },
            "rs16891982": {
                "gene": "SLC45A2",
                "description": "Светлая кожа (Европа)",
                "interpretation": {
                    "GG": ("european", "Европейский вариант - светлая кожа"),
                    "CG": ("mixed", "Смешанный"),
                    "CC": ("ancestral", "Предковый вариант"),
                }
            },
            "rs12913832": {
                "gene": "HERC2/OCA2",
                "description": "Цвет глаз, Северная Европа",
                "interpretation": {
                    "GG": ("northern_european", "Голубые глаза - Северная Европа"),
                    "AG": ("mixed", "Обычно карие/ореховые глаза, реже зелёные"),
                    "AA": ("other", "Карие глаза"),
                }
            },
            "rs1800407": {
                "gene": "OCA2",
                "description": "Светлые глаза (Европа)",
                "interpretation": {
                    "TT": ("european", "Светлые глаза"),
                    "CT": ("mixed", "Смешанный"),
                    "CC": ("other", "Обычный вариант"),
                }
            },
        }
    },

    "east_asian": {
        "name": "Восточноазиатские маркеры",
        "snps": {
            "rs3827760": {
                "gene": "EDAR",
                "description": "Толстые волосы, лопатообразные резцы",
                "interpretation": {
                    "CC": ("east_asian", "Восточноазиатский вариант - толстые волосы"),
                    "CT": ("mixed", "Смешанный"),
                    "TT": ("other", "Не-азиатский вариант"),
                    "GG": ("east_asian", "Восточноазиатский вариант - толстые волосы"),
                    "AG": ("mixed", "Смешанный"),
                    "AA": ("other", "Не-азиатский вариант"),
                }
            },
            "rs17822931": {
                "gene": "ABCC11",
                "description": "Тип ушной серы",
                "interpretation": {
                    "TT": ("east_asian", "Сухая ушная сера (Восточная Азия)"),
                    "CT": ("mixed", "Влажная ушная сера, носитель варианта сухой"),
                    "CC": ("other", "Влажная ушная сера (Европа/Африка)"),
                }
            },
        }
    },

    "african": {
        "name": "Африканские маркеры",
        "snps": {
            "rs2814778": {
                "gene": "DARC (Duffy)",
                "description": "Duffy null - резистентность к малярии",
                "interpretation": {
                    "CC": ("african", "Duffy null - Африканское происхождение, защита от P.vivax"),
                    "CT": ("mixed", "Носитель"),
                    "TT": ("other", "Duffy positive"),
                }
            },
        }
    },

    "lactase": {
        "name": "Персистенция лактазы (география)",
        "snps": {
            "rs4988235": {
                "gene": "LCT (MCM6)",
                "description": "Переносимость лактозы",
                "interpretation": {
                    "TT": ("european_pastoral", "Европейский пастушеский вариант - переносит лактозу"),
                    "CT": ("mixed", "Частичная переносимость"),
                    "CC": ("ancestral", "Предковый вариант - непереносимость лактозы"),
                    "AA": ("european_pastoral", "Переносит лактозу"),
                    "AG": ("mixed", "Частичная переносимость"),
                    "GG": ("ancestral", "Непереносимость лактозы"),
                }
            },
            "rs182549": {
                "gene": "LCT",
                "description": "Переносимость лактозы",
                "interpretation": {
                    "TT": ("european_pastoral", "Переносит лактозу"),
                    "CT": ("mixed", "Частичная переносимость"),
                    "CC": ("ancestral", "Предковый вариант - непереносимость лактозы"),
                }
            },
        }
    },
}

def load_genome():
    """Load genome data into a dictionary"""
    genome = {}
    with open(GENOME_FILE, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) >= 4:
                rsid, chrom, pos, genotype = parts[0], parts[1], parts[2], parts[3]
                genome[rsid] = {
                    'chromosome': chrom,
                    'position': pos,
                    'genotype': genotype
                }
    return genome


def analyze_ancestry(genome):
    """Analyze ancestry markers"""
    results = {}

    for category, cat_info in ANCESTRY_SNPS.items():
        cat_results = []
        for snp_id, snp_info in cat_info['snps'].items():
            result = {
                'snp_id': snp_id,
                'gene': snp_info['gene'],
                'description': snp_info['description'],
                'found': False,
                'genotype': None,
                'origin': None,
                'interpretation': None
            }

            if snp_id in genome:
                result['found'] = True
                genotype = genome[snp_id]['genotype']
                result['genotype'] = genotype

                # Try to find interpretation
                interp = snp_info.get('interpretation', {})
                for gt in [genotype, genotype[::-1] if len(genotype) == 2 else genotype]:
                    if gt in interp:
                        result['origin'], result['interpretation'] = interp[gt]
                        break

            cat_results.append(result)
        results[category] = cat_results

    return results


def determine_sex(genome):
    """Determine genetic sex from the share of called Y-chromosome markers"""
    # Exports for women also list Y markers, but almost all are no-calls
    calls = [set(d['genotype']) <= set('ACGTDI') and d['genotype'] != ''
             for d in genome.values() if d['chromosome'] == 'Y']
    if not calls:
        return 'female'
    return 'male' if sum(calls) / len(calls) > 0.2 else 'female'


def haplogroup_section(title, result, fallback):
    """Format one haplogroup call for the report"""
    lines = [f"## {title}\n"]
    if result:
        lines.append(f"- **Гаплогруппа: {result['haplogroup']}**")
        lines.append(f"- Распространение: {result['description']}")
        lines.append(f"- Путь: {' → '.join(result['path'])}")
        lines.append(f"- Подтверждающие маркеры: {', '.join(result['evidence'])}")
    else:
        lines.append(f"- {fallback}")
    lines.append("")
    return lines


def generate_report(results, y_result, mt_result, sex):
    """Generate ancestry report"""
    report = []
    report.append("# 🌍 Анализ происхождения")
    report.append(f"\nДата анализа: {datetime.now().strftime('%Y-%m-%d %H:%M')}")
    report.append(f"\nГенетический пол: **{'Мужской' if sex == 'male' else 'Женский'}**")
    report.append("\n---\n")

    report.append("## ⚠️ Важно\n")
    report.append("- Это упрощённый анализ на основе отдельных SNP")
    report.append("- Для точного определения происхождения нужен анализ тысяч маркеров")
    report.append("- Рекомендуется загрузить данные в GEDmatch для детального анализа\n")
    report.append("---\n")

    # Ancestry Informative Markers
    report.append("## 🧬 Информативные маркеры происхождения (AIMs)\n")

    for category, cat_results in results.items():
        cat_name = ANCESTRY_SNPS[category]['name']
        report.append(f"### {cat_name}\n")
        report.append("| SNP | Ген | Генотип | Интерпретация |")
        report.append("|-----|-----|---------|---------------|")

        for r in cat_results:
            if r['found']:
                interp = r['interpretation'] or 'Нет данных'
                report.append(f"| {r['snp_id']} | {r['gene']} | **{r['genotype']}** | {interp} |")
            else:
                report.append(f"| {r['snp_id']} | {r['gene']} | - | Не найден |")
        report.append("")

    # Haplogroups
    if sex == 'male':
        report.extend(haplogroup_section("👨 Отцовская линия (Y-хромосома)", y_result,
                                         "Не определена по имеющимся маркерам"))
    report.extend(haplogroup_section("👩 Материнская линия (мтДНК)", mt_result,
                                     "Не определена (африканские линии L этот скрипт не различает)"))
    report.append("Каждая линия отражает только одного предка в каждом поколении.")

    # Summary
    report.append("\n---\n")
    report.append("## 📊 Сводка\n")

    # Count origins
    origin_counts = {}
    for cat_results in results.values():
        for r in cat_results:
            if r['origin']:
                origin_counts[r['origin']] = origin_counts.get(r['origin'], 0) + 1

    origin_labels = {
        'european': '🇪🇺 Европейское',
        'northern_european': '🇸🇪 Северно-европейское',
        'european_pastoral': '🐄 Европейское пастушеское',
        'east_asian': '🇯🇵 Восточноазиатское',
        'african': '🌍 Африканское',
        'ancestral': '🌿 Предковое',
        'mixed': '🔀 Смешанное',
        'other': '• Другое'
    }

    if origin_counts:
        for origin, count in sorted(origin_counts.items(), key=lambda x: -x[1]):
            label = origin_labels.get(origin, origin)
            report.append(f"- {label}: {count} маркеров")

    report.append("\n---\n")
    report.append("## 🔗 Рекомендуемые ресурсы\n")
    report.append("- **GEDmatch**: gedmatch.com - сравнение с базами данных (доступно полиции для генеалогического поиска)")
    report.append("- **YFull**: yfull.com - детальный Y-хромосомный анализ")
    report.append("- **FTDNA**: familytreedna.com - трансфер для гаплогрупп")

    return '\n'.join(report)


def main():
    print("=" * 60)
    print("АНАЛИЗ ПРОИСХОЖДЕНИЯ ПО ГЕНОМУ 23andMe")
    print("=" * 60)

    print("\n[1/4] Загрузка генома...")
    genome = load_genome()
    print(f"      Загружено {len(genome)} SNP")

    print("\n[2/4] Определение пола...")
    sex = determine_sex(genome)
    print(f"      Генетический пол: {'мужской' if sex == 'male' else 'женский'}")

    print("\n[3/4] Анализ маркеров происхождения...")
    results = analyze_ancestry(genome)

    print("      Определение гаплогрупп...")
    y_result = call_y_haplogroup(genome) if sex == 'male' else None
    mt_result = call_mt_haplogroup(genome)

    print("\n[4/4] Генерация отчёта...")
    report = generate_report(results, y_result, mt_result, sex)

    report_path = f"{REPORTS_PATH}/ancestry/report.md"
    os.makedirs(os.path.dirname(report_path), exist_ok=True)
    with open(report_path, 'w', encoding='utf-8') as f:
        f.write(report)
    print(f"      → {report_path}")

    print("\n" + "=" * 60)
    print("АНАЛИЗ ЗАВЕРШЁН")
    print("=" * 60)


if __name__ == "__main__":
    main()
