"""Download public publication metadata only. Use a fresh cache for each sweep."""
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

START, END = '2016-12-13', '2026-12-12'
BASE = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?'


def collect(item):
    name, term = item
    query = f'({term}) AND FIRST_PDATE:[{START} TO {END}]'
    cursor, seen = '*', set()
    for page in range(200):
        path = Path(f'{name}-{page}.json')
        args = dict(query=query, format='json', pageSize=200, resultType='core')
        if page:
            args['cursorMark'] = cursor
        if not path.exists():
            for attempt in range(4):
                try:
                    with urlopen(BASE + urlencode(args), timeout=120) as r:
                        data = r.read()
                    json.loads(data)['resultList']['result']
                    path.write_bytes(data)
                    break
                except (OSError, ValueError, KeyError) as exc:
                    print(name, page, exc, flush=True)
                    if attempt == 3:
                        raise
                    time.sleep(3 * (attempt + 1))
        d = json.loads(path.read_bytes())
        assert d['request']['queryString'] == query and d['request']['cursorMark'] == cursor
        records = d['resultList']['result']
        seen.update((x['source'], x['id']) for x in records)
        print(name, page, len(seen), d['hitCount'], flush=True)
        if len(seen) == d['hitCount']:
            return
        if not records or d['nextCursorMark'] == cursor:
            raise ValueError(name)
        cursor = d['nextCursorMark']
    raise ValueError(name)


if __name__ == '__main__':
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(collect, json.loads(Path('queries.json').read_text()).items()))
