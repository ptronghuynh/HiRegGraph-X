from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import subprocess,sys,hashlib
import pandas as pd
with TemporaryDirectory(dir='.') as tmp:
    checks = {n:h for h,n in (line.split() for line in Path('SHA256SUMS.txt').read_text().splitlines())}
    for part in ['S1.zip','S2.zip']:
        with open(part,'rb') as fp:
            assert hashlib.file_digest(fp,'sha256').hexdigest() == checks[part],part
        with ZipFile(part) as archive:
            archive.extractall(tmp)
    # Keep the v2.1 numerical inputs and render the current manuscript.
    for name in ('publish.py', 'exhibits.py', 'manuscript.txt'):
        (Path(tmp)/name).write_bytes(Path(name).read_bytes())
    for script in ['scores.py','composition.py','matched_ci.py','intervals.py','additional.py','sensitivity/contrasts.py','sensitivity/joint.py','publish.py']:
        subprocess.run([sys.executable,script],cwd=tmp,check=True)
    for f in ['sensitivity/paired.csv','sensitivity/zeros.csv','sensitivity/joint_gc_nonzero.csv','sensitivity/sensitivity.csv','metrics.csv','bootstrap.csv','matched_ci.csv','composition.csv','tables/sweep.csv','tables/ablation.csv','tables/baselines.csv','tables/alpha.csv','tables/controls.csv','tables/phases.csv']:
        pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(Path(tmp)/f),check_exact=True)
        print(f,'PASS')
    assert (Path(tmp)/'main.tex').read_bytes()==Path('main.tex').read_bytes()
    print('LaTeX source matches')
    for path in sorted(Path('tables').glob('paper_*.csv'))+[Path('DOI_check.csv')]:
        assert path.read_bytes()==(Path(tmp)/path).read_bytes(),path
    print('All displayed tables and the citation index match')

