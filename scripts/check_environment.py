"""Read-only environment assessment, usable before MCP or scientific deps exist."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def main():
    data=Path(os.environ.get('PQCD_DATA_DIR', str(Path.home()/'PQCD_Master_Data'))).expanduser()
    requirements=Path(__file__).resolve().parents[1]/'requirements.txt'
    result={'status':'needs_setup','data_dir':str(data)}
    try:
        settings=json.loads((data/'config.json').read_text(encoding='utf-8'))
        acceptance=json.loads((data/'environment_check.json').read_text(encoding='utf-8'))
        interpreter=Path(settings['python'])
        if acceptance.get('status')!='ok':raise ValueError('Previous environment acceptance did not pass')
        if not interpreter.is_file():raise ValueError('Configured Python is missing')
        expected=hashlib.sha256(requirements.read_bytes()).hexdigest()
        if settings.get('requirements_sha256') not in (None,expected):
            raise ValueError('Dependency requirements changed; environment needs acceptance')
        environment=dict(os.environ,**settings.get('runtime_env',{}))
        environment['PATH']=os.pathsep.join([str(interpreter.parent),*settings.get('path_entries',[]),environment.get('PATH','')])
        # A saved success alone cannot hide a removed/broken package or executable.
        code="import mcp,yaml,sympy,symengine,flint,numpy,scipy,vegas,gvar,matplotlib,shutil,json,os; assert all(shutil.which(n) for n in (json.loads(os.environ.get('PQCD_CXX_JSON','[\"c++\"]'))[0],'pkg-config','clang-format'))"
        check=subprocess.run([str(interpreter),'-B','-c',code],env=environment,capture_output=True,text=True,timeout=30)
        if check.returncode:raise ValueError(check.stderr[-1800:] or 'Dependency import failed')
        result.update(status='ready',python=str(interpreter),reason='Saved acceptance and current imports/executable discovery passed; use pqcd_doctor when connected.')
    except (OSError,ValueError,KeyError,TypeError,subprocess.TimeoutExpired) as exc:
        result['reason']=str(exc)
    print(json.dumps(result,ensure_ascii=False))


if __name__=='__main__':main()
