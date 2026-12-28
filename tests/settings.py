"""Settings shared by the live-server tests."""

import os

# Contact address sent to NCBI by the live-server tests. Taken from the
# environment so nobody's address is baked into the repository or sent
# without them opting in; NCBI accepts requests without one.
TEST_EMAIL = os.environ.get("GEENEUS_TEST_EMAIL")
