"""Generate optional display-only profiles from downloaded FishBase 24.07 tables."""
import argparse
import csv
from collections import defaultdict
import html
import json
from pathlib import Path
import re


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tables', type=Path, help='Directory with FishBase species.parquet and comnames.parquet')
    parser.add_argument('reference_tsv', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    import duckdb
    from opencc import OpenCC

    with args.reference_tsv.open(encoding='utf-8', newline='') as handle:
        names = {row['species'] for row in csv.DictReader(handle, delimiter='\t')}
    db = duckdb.connect()
    db.read_parquet(str(args.tables/'species.parquet')).create_view('species')
    db.read_parquet(str(args.tables/'comnames.parquet')).create_view('common_names')
    species = defaultdict(list)
    for code, scientific, habitat, salt in db.execute("""
        SELECT SpecCode, Genus || ' ' || Species, DemersPelag, Saltwater FROM species
    """).fetchall():
        if scientific in names:
            species[scientific].append((code, habitat, salt))
    requested = {matches[0][0] for matches in species.values() if len(matches) == 1}
    chinese = defaultdict(lambda: defaultdict(set))
    convert = OpenCC('t2s').convert
    for code, name, encoded, name_type in db.execute("""
        SELECT SpecCode, ComName, UnicodeText, NameType FROM common_names
        WHERE Language = 'Mandarin Chinese' AND C_Code = '156'
          AND NOT coalesce(Misspelling, false) AND NameType IN ('FAO', 'Vernacular')
    """).fetchall():
        if code not in requested:
            continue
        readable = convert(html.unescape(encoded or name or '')).strip()
        if re.fullmatch(r'[\u3400-\u9fff\U00020000-\U0002fa1f]{2,24}', readable):
            chinese[code][name_type].add(readable)

    habitats = {'reef-associated':'在礁区活动','demersal':'栖息于底层水域',
                'benthopelagic':'在近底水层活动','bathydemersal':'在较深水域的底层活动',
                'bathypelagic':'在较深处的水层活动','pelagic-oceanic':'在外海水层活动',
                'pelagic-neritic':'在近海水层活动'}
    profiles = {}
    for scientific,matches in sorted(species.items()):
        if len(matches) != 1:
            continue
        code, habitat, salt = matches[0]
        alternatives = chinese[code]['FAO'] or chinese[code]['Vernacular']
        zh = next(iter(alternatives)) if len(alternatives) == 1 else None
        zone = habitats.get(habitat)
        intro = f'FishBase 记录为海水鱼，{zone}。' if salt and zone else 'FishBase 记录为海水鱼。' if salt else '可在 FishBase 查看该种的栖息环境。'
        links = [{'label':'FishBase 物种资料','url':f'https://www.fishbase.se/summary/{code}'}]
        if zh:
            links.insert(0,{'label':'FishBase 中文名','url':f'https://www.fishbase.se/ComNames/{code}'})
        profiles[scientific] = {'zh':zh,'intro':intro,'sources':links}
    output = {'source_note':'FishBase 24.07（CC BY-NC 4.0）。按相同学名匹配，中文名转简体；名称存在歧义时保留学名。',
              'species':profiles}
    args.output.write_text(json.dumps(output,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf-8')
    print(f'{len(profiles)}/{len(names)} profiles, {sum(item["zh"] is not None for item in profiles.values())} Chinese names')


if __name__ == '__main__':
    main()
