#!/usr/bin/env python3
"""No R, no retained artifacts: exercise failure archive terminal reporting."""
import hashlib,json,pathlib,subprocess,sys,tempfile,unittest,zipfile
RUNNER=pathlib.Path(__file__).resolve().parents[1]/"R17"/"run-retained.py"
class Report(unittest.TestCase):
    def test_failure_receipt(self):
        with tempfile.TemporaryDirectory() as t:
            d=pathlib.Path(t)
            clone=d/"clone"; clone.mkdir()
            out=d/"out"
            p=subprocess.run([sys.executable,str(RUNNER),str(clone),str(d/"retained"),str(d/"absent.zip"),str(out),"--phase","compat","--source","0"*40,"--authorize"],capture_output=True,text=True)
            self.assertEqual(p.returncode,2,p.stderr)
            z=out/"R17-compat-return.zip"
            self.assertTrue(z.is_file())
            self.assertEqual(p.stdout.strip().rsplit(" ",1)[-1],hashlib.sha256(z.read_bytes()).hexdigest())
            with zipfile.ZipFile(z) as f:
                self.assertIsNone(f.testzip())
                status=json.loads(f.read("status.json"))
                self.assertFalse(status["processes_exit_zero"])
                self.assertEqual(status["codes"]["runner"],1)
                for line in f.read("SHA256SUMS").decode().splitlines():
                    h,n=line.split("  ",1)
                    self.assertEqual(h,hashlib.sha256(f.read(n)).hexdigest())
if __name__=="__main__": unittest.main()
