"""Numerical worker; parameters are JSON data, never executable model code."""
import hashlib
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from tools.numeric_evaluate.cpp_program import calculate_cpp, generate
from tools.convolution_artifact import load_convolution_artifact


def main():
    source,target=map(Path,sys.argv[1:3])
    operation=sys.argv[4] if len(sys.argv)>4 else 'integrate'
    if operation not in ('generate','integrate'):raise ValueError('Unknown stage-five operation')
    payload=load_convolution_artifact(source)
    if operation=='generate':
        root,config,channels,totals,manifest=generate(payload,json.loads(sys.argv[3]),
            target.parent/'numerical_program',source_path=source)
        print('Numerical program generated without compilation or integration:',root)
        return
    result=calculate_cpp(payload,json.loads(sys.argv[3]),
                         target.parent/'numerical_program', source_path=source)
    result.update({'source':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest()})
    target.write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
    print('Numerical components:',len(result['components']))


if __name__=='__main__': main()
