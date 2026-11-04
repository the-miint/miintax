import click
import polars as pl

from ._integrate import driver
from ._constants import Accession, Lineage


@click.group()
def cli():
    pass


@cli.command()
@click.option("--gtdb-version", type=str, required=False, default="220")
@click.option("--ltp-version", type=str, required=False, default="08_2023")
@click.option("--silva-version", type=str, required=False, default="138.2")
@click.option(
    "--placement-path", type=str, required=False, default="placement.rt.jplace"
)
@click.option("--output", type=click.Path(exists=False), required=True)
def combine_raw(gtdb_version, ltp_version, silva_version, placement_path, output):
    ltp, gtdb, silva, placements = driver(
        ltp_version=ltp_version,
        gtdb_version=gtdb_version,
        silva_version=silva_version,
        placement_path=placement_path,
    )

    tips = [n.name for n in placements.tree.tips()]

    # fmt: off
    primary_taxonomy = (pl.concat([ltp.primary_taxonomy(), 
                                    gtdb.primary_taxonomy()])
                          .sort(by=Lineage.greengenes2.name)
                          .filter(pl.col(Accession.greengenes2).is_in(tips))
                          .collect())
    secondary_taxonomy = (ltp.secondary_taxonomy()
                             .filter(pl.col(Accession.greengenes2).is_in(tips)))

    # fmt: on
    primary_taxonomy.write_csv(
        output + ".primary.tsv", separator="\t", include_header=False
    )
    secondary_taxonomy.write_csv(
        output + ".secondary.tsv", separator="\t", include_header=False
    )


if __name__ == "__main__":
    cli()
