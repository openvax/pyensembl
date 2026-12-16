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

"""Exon feature model representing an annotated exonic locus."""

from .locus import Locus
from .versioned_ids import format_versioned_id


class Exon(Locus):
    """Annotated exon localized to a genomic interval.

    Parameters
    ----------
    exon_id : str
        Stable exon identifier (e.g. ``"ENSE00001146308"``).
    contig : str
        Chromosome or contig name.
    start : int
        One-based inclusive start coordinate on ``contig``.
    end : int
        One-based inclusive end coordinate on ``contig``.
    strand : str
        Strand orientation (``"+"`` or ``"-"``).
    gene_name : str or None
        Symbol of the parent gene.
    gene_id : str
        Stable identifier of the parent gene.
    exon_version : int, optional
        Ensembl annotation version for this exon, or ``None``.
    """

    def __init__(
        self,
        exon_id,
        contig,
        start,
        end,
        strand,
        gene_name,
        gene_id,
        exon_version=None,
    ):
        Locus.__init__(self, contig, start, end, strand)
        self.exon_id = exon_id
        self.gene_name = gene_name
        self.gene_id = gene_id
        self.exon_version = exon_version

    @property
    def id(self):
        """
        Alias for exon_id necessary for backward compatibility.
        """
        return self.exon_id

    @property
    def version(self):
        """Alias for :attr:`exon_version`."""
        return self.exon_version

    @property
    def versioned_exon_id(self):
        """``exon_id.exon_version`` when available, else ``exon_id``."""
        if self.exon_version is None:
            return self.exon_id
        return format_versioned_id(self.exon_id, self.exon_version)

    @property
    def versioned_id(self):
        """Alias for :attr:`versioned_exon_id`."""
        return self.versioned_exon_id

    def __str__(self):
        return (
            "Exon(exon_id='%s',"
            " gene_id='%s',"
            " gene_name='%s',"
            " contig='%s',"
            " start=%d,"
            " end=%s,"
            " strand='%s')"
        ) % (
            self.exon_id,
            self.gene_id,
            self.gene_name,
            self.contig,
            self.start,
            self.end,
            self.strand,
        )

    def __eq__(self, other):
        if not isinstance(other, Exon):
            raise TypeError(
                "Cannot compare %s and %s"
                % (self.__class__.__name__, other.__class__.__name__)
            )
        return (
            self.contig == other.contig
            and self.start == other.start
            and self.end == other.end
            and self.strand == other.strand
            and self.id == other.id
        )

    def __hash__(self):
        return hash(self.id)

    def to_dict(self):
        state_dict = Locus.to_dict(self)
        state_dict["exon_id"] = self.id
        state_dict["gene_name"] = self.gene_name
        state_dict["gene_id"] = self.gene_id
        state_dict["exon_version"] = self.exon_version
        return state_dict
