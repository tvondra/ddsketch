-- percentile_of with an array of values
WITH data AS (SELECT i / 50.0 AS v FROM generate_series(-5000, 5000) s(i))
SELECT
    f,
    abs(a - b) < 0.05
FROM (
    SELECT
      unnest(ARRAY[-100.0, -75.0, -50.0, -25.0, 0.0, 25.0, 50.0, 75.0, 100.0]) f,
      unnest((SELECT ddsketch_percentile_of(ddsketch(data.v, 0.05, 1024), ARRAY[-100.0, -75.0, -50.0, -25.0, 0.0, 25.0, 50.0, 75.0, 100.0]) FROM data)) a,
      unnest((SELECT array_agg((SELECT percent_rank(f) WITHIN GROUP (ORDER BY v) FROM data)) foo FROM unnest(ARRAY[-100.0, -75.0, -50.0, -25.0, 0.0, 25.0, 50.0, 75.0, 100.0]) f)) AS b
) foo;

-- percentile_of and individual values
WITH
    data AS (SELECT i / 50.0 AS v FROM generate_series(-5000, 5000) s(i))
SELECT
    f,
    abs(a - b) < 0.05
FROM (
    SELECT
        f,
        (SELECT ddsketch_percentile_of(ddsketch(data.v, 0.05, 1024), f) FROM data) a,
        (SELECT percent_rank(f) WITHIN GROUP (ORDER BY v) FROM data) AS b
    FROM unnest(ARRAY[-100.0, -75.0, -50.0, -25.0, 0, 25.0, 50.0, 75.0, 100.0]) AS f
) foo;

-- <value,count> API with percentile_of and individual values
WITH
    data AS (SELECT i / 50.0 AS v, 1 + abs(mod(i,13)) AS c FROM generate_series(-500, 500) s(i)),
    data_expanded AS (SELECT foo.v FROM (SELECT data.c, data.v FROM data) foo, LATERAL generate_series(1, c))
SELECT
    f,
    abs(a - b) < 0.05
FROM (
    SELECT
      f,
      (SELECT ddsketch_percentile_of(ddsketch(data.v, data.c, 0.05, 1024), f) FROM data) a,
      (SELECT percent_rank(f) WITHIN GROUP (ORDER BY v) FROM data_expanded) AS b
    FROM unnest(ARRAY[-100.0, -75.0, -50.0, -25.0, 0, 25.0, 50.0, 75.0, 100.0]) AS f
) foo;

-- <value,count> API with percentile_of and an array
WITH
    data AS (SELECT i / 50.0 AS v, 1 + abs(mod(i,13)) AS c FROM generate_series(-500, 500) s(i)),
    data_expanded AS (SELECT foo.v FROM (SELECT data.c, data.v FROM data) foo, LATERAL generate_series(1, c))
SELECT
    f,
    abs(a - b) < 0.05
FROM (
    SELECT
      unnest(ARRAY[-100.0, -75.0, -50.0, -25.0, 0.0, 25.0, 50.0, 75.0, 100.0]) f,
      unnest((SELECT ddsketch_percentile_of(ddsketch(data.v, data.c, 0.05, 1024), ARRAY[-100.0, -75.0, -50.0, -25.0, 0.0, 25.0, 50.0, 75.0, 100.0]) FROM data)) a,
      unnest((SELECT array_agg((SELECT percent_rank(f) WITHIN GROUP (ORDER BY v) FROM data_expanded)) foo FROM unnest(ARRAY[-100.0, -75.0, -50.0, -25.0, 0.0, 25.0, 50.0, 75.0, 100.0]) f)) AS b
) foo;

-- Special probes have defined results independent of bucket mapping.
WITH sketch AS (
    SELECT ddsketch(v, 0.05, 16) AS s
    FROM (VALUES (-1.0), (0.0), (1.0)) t(v)
)
SELECT ddsketch_percentile_of(s, 'NaN'::float8) AS nan,
       ddsketch_percentile_of(s, '-Infinity'::float8) AS below,
       ddsketch_percentile_of(s, 'Infinity'::float8) AS above,
       ddsketch_percentile_of(s, ARRAY['NaN', '-Infinity', 'Infinity']::float8[]) AS probes
FROM sketch;

-- A singleton's matching bucket contributes one half, not zero.
SELECT ddsketch_percentile_of(ddsketch(1.0, 0.05, 16), 1.0) AS positive,
       ddsketch_percentile_of(ddsketch(-1.0, 0.05, 16), -1.0) AS negative;

-- Keep odd halves in both stores, without halving the zero bucket.
SELECT ddsketch_percentile_of(ddsketch(v, n, 0.05, 16), ARRAY[-1.0, 0.0, 1.0, 2.0]::float8[]) AS ranks
FROM (VALUES (-1.0, 3::bigint), (0.0, 2), (1.0, 3)) t(v, n);

-- The maximum (percentile 1.0) has to be one of the values in the sketch, even
-- for counts that can't be represented exactly as a double (i.e. above 2^53).
-- The rank of the percentile must not get rounded past the last value, which
-- for sketches without positive values used to produce a positive result.
WITH counts(c) AS (
    VALUES (9007199254740992::bigint), (9007199254740993), (9007199254740996),
           (4611686018427387904), (9223372036854775807)
)
SELECT c,
       ddsketch_percentile(ddsketch_add(NULL::ddsketch, -1.0, c, 0.05, 16), 1.0)
         = ddsketch_percentile(ddsketch_add(NULL::ddsketch, -1.0, 0.05, 16), 1.0) AS negative,
       ddsketch_percentile(ddsketch_add(NULL::ddsketch, 0.0, c, 0.05, 16), 1.0) = 0 AS zero,
       ddsketch_percentile(ddsketch_add(NULL::ddsketch, 1.0, c, 0.05, 16), 1.0)
         = ddsketch_percentile(ddsketch_add(NULL::ddsketch, 1.0, 0.05, 16), 1.0) AS positive,
       ddsketch_percentile(ddsketch_add(NULL::ddsketch, -1.0, c, 0.05, 16), ARRAY[0.0, 0.5, 1.0])
         = ddsketch_percentile(ddsketch_add(NULL::ddsketch, -1.0, 0.05, 16), ARRAY[0.0, 0.5, 1.0]) AS percentiles
  FROM counts ORDER BY c;

-- negative values and zeroes, with the counts adding up to the largest bigint
SELECT ddsketch_percentile(ddsketch(v, c, 0.05, 16), 0.0) < 0 AS min_is_negative,
       ddsketch_percentile(ddsketch(v, c, 0.05, 16), 1.0) = 0 AS max_is_zero
  FROM (VALUES (-5.0, 4611686018427387904::bigint),
               ( 0.0, 4611686018427387903::bigint)) t(v, c);
