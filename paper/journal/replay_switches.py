"""Post hoc hourly switches on fixed synthetic commands. No study output writes."""
from audit import HERE, ROOT, digest, np, pd, read, replay, require


def compare():
    cfg = read(HERE / 'settings.json')
    folder = ROOT / 'journal-runs' / 'replication'
    manifest = read(folder / 'manifest.json')
    require(manifest == read(ROOT / 'docs/journal/manifest_replication.json'), 'design')
    rows = []
    for case in manifest['cases']:
        key = case['key']
        record = read(folder / (key + '.json'))
        path = folder / (key + '.npz')
        require(record['case'] == case and digest(path) == record['archive_sha256'], key)
        energy = record['energy']
        with np.load(path, allow_pickle=False) as a:
            require(a['hours'] == 1, key)
            def hourly(method):
                score = replay(a, method, cfg['width'], cfg['albedo'], cfg['cells'])[0]
                np.testing.assert_allclose(score.sum(), energy[method], rtol=1e-10, atol=0)
                return score
            common, project, anderson = map(hourly, ('uniform', 'repo_lp', 'satlib'))
            original = np.maximum(common, project)
            np.testing.assert_allclose(original, hourly('hybrid'), rtol=1e-10, atol=0)
            alternate = np.maximum(common, anderson)
            for name, scores in [('registered', original), ('Anderson', alternate),
                                 ('both', np.maximum(alternate, project))]:
                pp = 100 * (energy['full'] - scores.sum()) / energy['slope_aware']
                rows.append((name, case['kind'], case['unit'], pp))
    frame = pd.DataFrame(rows, columns=['switch', 'kind', 'unit', 'pp'])
    for name, group in frame.groupby('switch'):
        profiles = group.groupby(['kind', 'unit']).pp.median()
        print(name, profiles.median(), 'pp,', len(profiles), 'profiles,',
              int((group.pp > 0).sum()), 'positive annual cases of', len(group))


if __name__ == '__main__':
    compare()
