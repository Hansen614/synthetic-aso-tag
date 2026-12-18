import RNA,pytest,subprocess,math
from pathlib import Path
from accessibility import matrix,extract
ROOT=Path(__file__).resolve().parents[1]

@pytest.mark.parametrize('W,L,u,start',[(80,40,20,43),(120,80,22,34),(160,120,20,51)])
def test_full_core_coordinate_against_actual_RNAplfold(tmp_path,W,L,u,start):
    seq='GCGCGCGCAAAAAAGCGCGCGCTTAAGGATGCCAAACTAGCTAGGCAATCG'*4
    argv=[str(ROOT/'environment/vienna-cli/bin/RNAplfold'),'-W',str(W),'-L',str(L),'-u',str(u),'-T','37']
    (tmp_path/'input.fa').write_text('>coordinate_control\n'+seq+'\n')
    p=subprocess.run(argv,input=(tmp_path/'input.fa').read_text(),text=True,capture_output=True,cwd=tmp_path,check=True)
    (tmp_path/'command.txt').write_text(repr(argv));(tmp_path/'stdout.log').write_text(p.stdout);(tmp_path/'stderr.log').write_text(p.stderr)
    cli={}
    for line in (tmp_path/'coordinate_control_lunp').read_text().splitlines():
        if line.lstrip().startswith('#') or not line.strip():continue
        parts=line.split();cli[int(parts[0])]=parts
    end=start+u;expected=float(cli[end][u]);actual=extract(matrix(seq,W,L,u),start,u)['P_unpaired_core']
    assert actual==pytest.approx(expected,rel=2e-6,abs=1e-16)
    assert not math.isclose(actual,float(cli[end+1][u]),rel_tol=1e-3,abs_tol=0)
    # Released 2.7.2 wrapper matches end indexing despite its docstring.
    wrapper=RNA.pfl_fold_up(seq,u,W,L)
    assert actual==pytest.approx(wrapper[end][u],rel=1e-10)

def test_unpairable_toy_fullcore():
    rows=matrix('A'*100,80,40,20)
    assert extract(rows,40,20)['P_unpaired_core']==pytest.approx(1)
