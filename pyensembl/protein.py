# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Lightweight protein identity view associated with a transcript."""

from serializable import Serializable

from .versioned_ids import format_versioned_id


class Protein(Serializable):
    """
    Lightweight view object exposing the protein identity for a transcript.
    Accessed via :attr:`Transcript.protein`.
    """

    def __init__(self, protein_id, protein_version=None, genome=None):
        self.protein_id = protein_id
        self.protein_version = protein_version
        # Optional genome reference so ``fasta_version`` can consult the
        # protein FASTA's :class:`SequenceData`. Defaults to ``None`` for
        # back-compat (callers constructing ``Protein`` outside of
        # :class:`Transcript` won't have a meaningful genome).
        self.genome = genome

    @property
    def id(self):
        """Alias for :attr:`protein_id`."""
        return self.protein_id

    @property
    def version(self):
        """Alias for :attr:`protein_version`."""
        return self.protein_version

    @property
    def versioned_protein_id(self):
        """``protein_id.protein_version`` when available, else ``protein_id``."""
        if self.protein_version is None:
            return self.protein_id
        return format_versioned_id(self.protein_id, self.protein_version)

    @property
    def versioned_id(self):
        """Alias for :attr:`versioned_protein_id`."""
        return self.versioned_protein_id

    @property
    def fasta_version(self):
        """
        Integer version that the protein FASTA header carried for this
        ``protein_id``, or ``None`` if the FASTA didn't carry one (older
        Ensembl releases shipped bare headers) or the genome has no
        protein FASTA attached.

        Differs from :attr:`protein_version` (which comes from the GTF's
        ``protein_version`` attribute). When the two disagree, the FASTA
        version is the authoritative source-of-truth for the bytes
        returned by :meth:`Transcript.protein_sequence`.
        """
        if self.genome is None:
            return None
        if not self.genome.requires_protein_fasta:
            return None
        return self.genome.protein_sequences.fasta_version(self.protein_id)

    def __eq__(self, other):
        return (
            type(self) is type(other)
            and self.protein_id == other.protein_id
            and self.protein_version == other.protein_version
        )

    def __hash__(self):
        return hash((self.protein_id, self.protein_version))

    def __str__(self):
        return "Protein(protein_id='%s', protein_version=%s)" % (
            self.protein_id,
            self.protein_version,
        )

    def __repr__(self):
        return str(self)

    def to_dict(self):
        return {
            "protein_id": self.protein_id,
            "protein_version": self.protein_version,
        }
