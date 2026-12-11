import pyarrow.parquet as pq
import fsspec
import aiohttp
import logging
import time
import os
import sys

log_file = str(snakemake.log[0])

os.makedirs(os.path.dirname(log_file), exist_ok=True)

sys.stdout = open(log_file, "a", buffering=1)
sys.stderr = sys.stdout

logging.basicConfig(
    filename=str(snakemake.log[0]),
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s"
)

study_id = snakemake.params.study_id
dataset_id = snakemake.wildcards.dataset_id

chromosome = snakemake.params.chromosome
position = snakemake.params.position
window = snakemake.params.window

BASE_URL = "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats"

url = f"{BASE_URL}/{study_id}/{dataset_id}/{dataset_id}.all.parquet"

logging.info(f"Querying {url}")

# Retry settings
max_retries = 5
retry_delay = 10

# Output file
output = str(snakemake.output[0])
tmp_output = output + ".tmp"

for attempt in range(1, max_retries + 1):

    try:

        logging.info(f"Attempt {attempt}/{max_retries}")

        # Create a fresh filesystem for each attempt
        fs = fsspec.filesystem(
            "http",
            skip_instance_cache=True,
            client_kwargs={
                "trust_env": True,
                "timeout": aiohttp.ClientTimeout(
                    total=600,
                    connect=60,
                    sock_read=180
                )
            }
        )

        with fs.open(
            url,
            "rb",
            block_size=1024**2
        ) as f:

            table = pq.read_table(
                f,
                filters=[
                    ("chromosome", "=", chromosome),
                    ("position", ">=", position - window),
                    ("position", "<=", position + window)
                ],
                use_threads=False,
                pre_buffer=False
            )

        df = table.to_pandas()

        logging.info(f"Extracted {len(df)} associations")

        # Write to temporary output first
        df.to_csv(
            tmp_output,
            sep="\t",
            index=False
        )

        # Rename only after successful completion
        os.replace(tmp_output, output)

        logging.info("Successfully completed")

        break

    except Exception as e:

        logging.exception(
            f"Attempt {attempt}/{max_retries} failed: {e}"
        )

        if os.path.exists(tmp_output):
            os.remove(tmp_output)

        if attempt == max_retries:
            logging.error("All retry attempts failed")
            raise

        wait = retry_delay * 2**(attempt - 1)

        logging.info(f"Retrying in {wait} seconds")

        time.sleep(wait)
