
import os, unittest
from estest import ESPRESOTest

class Coupling(unittest.TestCase):

    def setUp(self):
        ESPRESOTest.path = os.path.dirname(__file__)
        ESPRESOTest.args = [ "etype", 1, 1, 1, 1, 3, 15 ]
        ESPRESOTest.processes = 1
        ESPRESOTest.set_threads(1)

    def tearDown(self):
        ESPRESOTest.clean("results")
        ESPRESOTest.clean("dummy")
        ESPRESOTest.clean("precice-run")
        ESPRESOTest.clean("precice-profiling")

    def test_correctness(self):
        for etype in [ "  SQUARE4", "  SQUARE8", "TRIANGLE3", "TRIANGLE6" ]:
            yield run, etype

def run(etype):
    ESPRESOTest.args[0] = etype
    ESPRESOTest.run_coupled()
    ESPRESOTest.compare_emr(".".join([etype, "emr"]))

run.coupling = 1
run.correcness = 1
run.generator = 1