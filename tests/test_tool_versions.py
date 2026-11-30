import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "scripts")
)

from pipeline import conda_package_version, require_tools


class ToolVersionTests(unittest.TestCase):

    def test_conda_package_version(self):
        with tempfile.TemporaryDirectory() as folder:
            prefix = Path(folder)
            executable = prefix / "bin/mapper.pl"
            executable.parent.mkdir()
            executable.touch()

            metadata = prefix / "conda-meta"
            metadata.mkdir()

            record = {
                "name": "mirdeep2",
                "version": "2.0.1.3",
                "build": "hdfd78af_2",
                "files": ["bin/mapper.pl"]
            }

            (metadata / "mirdeep2-2.0.1.3-hdfd78af_2.json").write_text(
                json.dumps(record)
            )

            self.assertEqual(
                conda_package_version(executable, "mirdeep2"),
                "mirdeep2 2.0.1.3 (hdfd78af_2)"
            )

    def test_unknown_version_does_not_execute_perl_script(self):
        with patch("pipeline.shutil.which", return_value="/usr/bin/mapper.pl"), \
             patch("pipeline.conda_package_version", return_value=None), \
             patch("pipeline.subprocess.run") as run:

            result = require_tools(["mapper.pl"])

            self.assertEqual(
                result["mapper.pl"],
                "Disponible (versión no determinada)"
            )

            run.assert_not_called()

    def test_missing_tool_is_rejected(self):
        with patch("pipeline.shutil.which", return_value=None):
            with self.assertRaises(RuntimeError):
                require_tools(["mapper.pl"])


if __name__ == "__main__":
    unittest.main()
