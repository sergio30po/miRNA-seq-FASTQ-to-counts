"""Verify Docker distribution copies no user data and required executables."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class DockerPackagingTests(unittest.TestCase):
    def test_only_scripts_are_copied_to_docker(self):
        docker = (ROOT / "Dockerfile").read_text()
        self.assertIn("COPY --chown=$MAMBA_USER:$MAMBA_USER scripts/", docker)
        self.assertNotIn("COPY .", docker)
        self.assertIn("ENTRYPOINT []", docker)
        self.assertIn("/opt/conda/envs/mirna-fastq-counts/bin", docker)

    def test_no_fastq_or_references_in_image(self):
        dockerignore = (ROOT / ".dockerignore").read_text().splitlines()
        for expected in ("*.fastq", "*.fastq.gz", "*.ebwt", "*.fasta", "data/", "references/"):
            self.assertIn(expected, dockerignore)


if __name__ == "__main__":
    unittest.main()