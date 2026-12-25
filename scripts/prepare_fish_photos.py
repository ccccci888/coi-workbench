"""Stage openly licensed iNaturalist reference photos for visual review."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from io import BytesIO
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode, urlsplit
from urllib.request import Request, urlopen

from PIL import Image, ImageOps


ROOT = Path(__file__).resolve().parents[1]
STATIC = ROOT / 'src/fishbarcode/workbench/static'
USER_AGENT = 'FishCOIWorkbench/1.0 (course project; fish species reference thumbnails)'
LICENSES = {
    'cc0': ('CC0 1.0', 'https://creativecommons.org/publicdomain/zero/1.0/'),
    'cc-by': ('CC BY 4.0', 'https://creativecommons.org/licenses/by/4.0/'),
    'cc-by-sa': ('CC BY-SA 4.0', 'https://creativecommons.org/licenses/by-sa/4.0/'),
}


def request(url, accept):
    headers = {'User-Agent': USER_AGENT, 'Accept': accept}
    with urlopen(Request(url, headers=headers), timeout=14) as response:
        return response.read()


def names_by_reference_coverage(include_latin_only=False):
    profiles = {}
    for filename in ('fish-profiles-expanded.json', 'fish-profiles.json'):
        profiles.update(json.loads((STATIC / filename).read_text(encoding='utf-8'))['species'])
    with (ROOT / 'app_assets/coi-expanded-v1/reference.tsv').open(encoding='utf-8', newline='') as handle:
        counts = Counter(row['species'] for row in csv.DictReader(handle, delimiter='\t'))
    named = {name for name, profile in profiles.items() if profile.get('zh')}
    return [name for name in sorted(counts, key=lambda name: (name not in named, -counts[name], name))
            if (include_latin_only or name in named) and re.fullmatch(r'[A-Z][a-z]+ [a-z]+', name)]


def candidates(name):
    params = urlencode({
        'taxon_name': name, 'quality_grade': 'research', 'photo_license': ','.join(LICENSES),
        'photos': 'true', 'per_page': 12,
    })
    response = json.loads(request(f'https://api.inaturalist.org/v1/observations?{params}', 'application/json'))
    for observation in response['results']:
        taxon = observation.get('taxon') or {}
        if (taxon.get('name') != name or taxon.get('rank') != 'species'
                or observation['quality_grade'] != 'research' or observation.get('captive')
                or not observation.get('identifications_most_agree') or observation.get('identifications_most_disagree')):
            continue
        for photo in observation['photos']:
            license = LICENSES.get(photo.get('license_code'))
            attribution = (photo.get('attribution') or '').strip()
            if license and attribution and not photo.get('hidden') and not photo.get('flags'):
                yield photo, license, attribution, observation['id']


def stage_photo(name, options, output):
    filename = name.lower().replace(' ', '-') + '.webp'
    for photo, (license_name, license_url), attribution, observation_id in options:
        path = urlsplit(photo['url']).path
        media = re.fullmatch(r'/photos/(\d+)/square\.(jpg|jpeg|png|webp)', path, re.IGNORECASE)
        if not media or int(media[1]) != photo['id']:
            continue
        picture = f'https://inaturalist-open-data.s3.amazonaws.com/photos/{photo["id"]}/medium.{media[2]}'
        try:
            payload = request(picture, 'image/*')
            with Image.open(BytesIO(payload)) as original:
                image = ImageOps.exif_transpose(original).convert('RGB')
                image.thumbnail((540, 450), Image.Resampling.LANCZOS)
                if min(image.size) < 120:
                    continue
                image.save(output / filename, 'WEBP', quality=83, method=5)
        except (URLError, TimeoutError, OSError):
            continue
        credit = re.sub(r'^[(]c[)]\s*|,\s*some rights reserved.*$', '', attribution).strip()
        return {
            'file': filename, 'width': image.width, 'height': image.height,
            'credit': credit if license_name != 'CC0 1.0' else 'iNaturalist',
            'license': license_name, 'license_url': license_url,
            'source': f'https://www.inaturalist.org/photos/{photo["id"]}',
            'observation': f'https://www.inaturalist.org/observations/{observation_id}',
        }
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='Staging directory for candidates and their source records')
    parser.add_argument('--limit', type=int, default=120, help='Maximum species to query in this run')
    parser.add_argument('--all-species', action='store_true', help='Include species without a verified Chinese name')
    args = parser.parse_args()
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    manifest = output / 'photos.json'
    photos = json.loads(manifest.read_text(encoding='utf-8')) if manifest.exists() else {}
    existing = json.loads((STATIC / 'fish-images.json').read_text(encoding='utf-8'))
    names = [name for name in names_by_reference_coverage(args.all_species) if name not in existing and name not in photos]
    next_request = 0.0
    consecutive_errors = 0
    with ThreadPoolExecutor(max_workers=3) as pool:
        pending = {}
        for index, name in enumerate(names[:args.limit], start=1):
            time.sleep(max(0, next_request - time.monotonic()))
            next_request = time.monotonic() + 1.2
            try:
                options = list(candidates(name))
            except (URLError, TimeoutError) as error:
                consecutive_errors += 1
                print(f'{name}: {error}', flush=True)
                delay = error.headers.get('Retry-After', '') if isinstance(error, HTTPError) else ''
                if isinstance(error, HTTPError) and error.code == 429:
                    next_request = time.monotonic() + max(60, int(delay) if delay.isdecimal() else 0)
                if consecutive_errors >= 4:
                    break
            else:
                consecutive_errors = 0
                if options:
                    pending[name] = pool.submit(stage_photo, name, options[:8], output)
            completed = [name for name, future in pending.items() if future.done()]
            for finished in completed:
                if photo := pending.pop(finished).result():
                    photos[finished] = photo
            if completed or index % 10 == 0:
                manifest.write_text(json.dumps(photos, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
            if index % 10 == 0:
                print(f'{index} species checked; {len(photos)} thumbnails staged', flush=True)
        for name, future in pending.items():
            if photo := future.result():
                photos[name] = photo
    manifest.write_text(json.dumps(photos, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'{len(photos)} candidate photos staged', flush=True)


if __name__ == '__main__':
    main()
