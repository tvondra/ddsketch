-- Empty arrays and NULL elements must identify the offending argument.
SELECT ddsketch_add(NULL::ddsketch, ARRAY[]::float8[], 0.05, 16);
SELECT ddsketch_percentile(ddsketch(1.0, 0.05, 16), ARRAY[]::float8[]);
SELECT ddsketch_percentile_of(ddsketch(1.0, 0.05, 16), ARRAY[]::float8[]);
SELECT ddsketch_add(NULL::ddsketch, ARRAY[1.0, NULL]::float8[], 0.05, 16);
SELECT ddsketch_percentile(ddsketch(1.0, 0.05, 16), ARRAY[0.5, NULL]::float8[]);
SELECT ddsketch_percentile_of(ddsketch(1.0, 0.05, 16), ARRAY[1.0, NULL]::float8[]);

-- An array with a single element is fine.
SELECT ddsketch_percentile(ddsketch(1.0, 0.05, 16), ARRAY[0.5]::float8[])
         = ARRAY[ddsketch_percentile(ddsketch(1.0, 0.05, 16), 0.5)] AS percentile,
       ddsketch_percentile_of(ddsketch(1.0, 0.05, 16), ARRAY[1.0]::float8[])
         = ARRAY[ddsketch_percentile_of(ddsketch(1.0, 0.05, 16), 1.0)] AS percentile_of;

-- A sketch or an array stored in a table is passed as a pointer to the tuple
-- (unless it's compressed, or small enough for a short header), and the
-- functions must not free it. The results are regular arrays, with no excess
-- bytes.
CREATE TEMP TABLE arrays_stored AS
SELECT ddsketch(i, 0.05, 64) AS s,
       array_agg(i / 20.0::float8 ORDER BY i) AS p,
       array_agg(i::float8 ORDER BY i) AS v
FROM generate_series(1, 20) i;

SELECT pg_column_size(s) BETWEEN 128 AND 1024 AS sketch_stored_inline,
       pg_column_size(p) BETWEEN 128 AND 1024 AS percentiles_stored_inline,
       pg_column_size(v) BETWEEN 128 AND 1024 AS values_stored_inline
FROM arrays_stored;

SELECT ddsketch_count(s) AS count,
       ddsketch_sum(s) BETWEEN 195 AND 225 AS sum,
       ddsketch_avg(s) BETWEEN 9.75 AND 11.25 AS avg,
       ddsketch_percentile(s, p)
         = (SELECT array_agg(ddsketch_percentile(s, x) ORDER BY x) FROM unnest(p) x) AS percentiles,
       ddsketch_percentile_of(s, v)
         = (SELECT array_agg(ddsketch_percentile_of(s, x) ORDER BY x) FROM unnest(v) x) AS percentiles_of,
       pg_column_size(ddsketch_percentile(s, p)) = pg_column_size(p) AS percentiles_size,
       pg_column_size(ddsketch_percentile_of(s, v)) = pg_column_size(v) AS percentiles_of_size
FROM arrays_stored;

-- The set-returning function keeps the pointer for all the rows it returns.
SELECT count(*) AS buckets, sum(bucket_count) AS count
FROM arrays_stored, ddsketch_buckets(s);

SELECT count(*) AS buckets, sum((b).bucket_count) AS count
FROM (SELECT ddsketch_buckets(s) AS b FROM arrays_stored) foo;

-- The sketch and the arrays are still intact.
SELECT ddsketch_count(s) AS count, array_length(p, 1) AS percentiles, array_length(v, 1) AS values,
       p[1] AS first_percentile, p[20] AS last_percentile, v[1] AS first_value, v[20] AS last_value
FROM arrays_stored;
