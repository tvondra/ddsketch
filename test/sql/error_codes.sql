-- Errors caused by invalid input have to be reported with a proper SQLSTATE,
-- so that they can be told apart and handled. Only "can't happen" errors
-- should be reported as internal errors (XX000).

-- run a statement, and return the SQLSTATE of the error (if any)
CREATE FUNCTION error_codes_sqlstate(p_sql text) RETURNS text AS $$
BEGIN
    EXECUTE p_sql;
    RETURN 'no error';
EXCEPTION WHEN OTHERS THEN
    RETURN SQLSTATE;
END;
$$ LANGUAGE plpgsql;

SELECT error_codes_sqlstate(stmt) AS sqlstate, stmt
  FROM (VALUES
    -- invalid parameters of a sketch
    (1, $$SELECT ddsketch(1.0, 0.5, 1024)$$),
    (2, $$SELECT ddsketch(1.0, 0.05, 5)$$),
    (3, $$SELECT ddsketch(1.0, NULL, 16)$$),
    (4, $$SELECT ddsketch_add(NULL::ddsketch, 1.0)$$),
    (5, $$SELECT ddsketch_add(NULL::ddsketch, 1.0, 0.05)$$),
    (6, $$SELECT * FROM ddsketch_info(0.5)$$),
    -- invalid values
    (10, $$SELECT ddsketch('Infinity'::float8, 0.05, 16)$$),
    (11, $$SELECT ddsketch(1.7e308::float8, 0.1, 16)$$),
    (12, $$SELECT ddsketch(1.0, 0::bigint, 0.05, 1024)$$),
    (13, $$SELECT ddsketch_add(NULL::ddsketch, 1.0, -1::bigint, 0.05, 1024)$$),
    (14, $$SELECT ddsketch_add(NULL::ddsketch, ARRAY[]::float8[], 0.05, 1024)$$),
    (15, $$SELECT ddsketch_add(NULL::ddsketch, ARRAY[1.0, NULL]::float8[], 0.05, 1024)$$),
    (16, $$SELECT ddsketch_add(NULL::ddsketch, ARRAY[[1.0], [2.0]]::float8[], 0.05, 1024)$$),
    -- sketch capacity and count
    (20, $$SELECT ddsketch(pow(2.0, i), 0.05, 16) FROM generate_series(1, 20) s(i)$$),
    (21, $$SELECT ddsketch_union(ddsketch(pow(2.0, i), 0.05, 16), ddsketch(pow(3.0, i), 0.05, 16)) FROM generate_series(1, 10) s(i)$$),
    (22, $$SELECT ddsketch(v, n, 0.05, 16) FROM (VALUES (0.0, 9223372036854775807::bigint), (1.0, 1)) t(v, n)$$),
    -- incompatible sketches
    (30, $$SELECT ddsketch_union(ddsketch(1.0, 0.05, 16), ddsketch(1.0, 0.01, 16))$$),
    (31, $$SELECT ddsketch(s) FROM (SELECT ddsketch(1.0, 0.05, 16) AS s UNION ALL SELECT ddsketch(1.0, 0.01, 16)) q$$),
    -- invalid percentiles and ranges
    (40, $$SELECT ddsketch_percentile(ddsketch(1.0, 0.05, 16), 1.5)$$),
    (41, $$SELECT ddsketch_percentile(ddsketch(1.0, 0.05, 16), ARRAY[0.5, -0.5])$$),
    (42, $$SELECT ddsketch_avg(ddsketch(1.0, 0.05, 16), 0.9, 0.1)$$),
    (43, $$SELECT ddsketch_sum(ddsketch(1.0, 0.05, 16), -1.0, 0.5)$$),
    (44, $$SELECT ddsketch_sum(ddsketch(1.0, 0.05, 16), 0.5, 1.5)$$),
    (45, $$SELECT * FROM ddsketch_buckets(0.05, 2.0, 1.0)$$),
    (46, $$SELECT * FROM ddsketch_buckets(0.05, 1.0, 'Infinity')$$),
    (47, $$SELECT * FROM ddsketch_buckets(0.1, -1.7e308, 1.0)$$),
    (48, $$SELECT * FROM ddsketch_buckets(0.1, -1.0, 1.7e308)$$),
    -- invalid text representation
    (50, $$SELECT 'flags 0 count x'::ddsketch$$),
    (51, $$SELECT 'flags 0 count 1 alpha 0.5 zero_count 1 maxbuckets 16 buckets 0 0'::ddsketch$$),
    -- valid statement
    (60, $$SELECT ddsketch(1.0, 0.05, 16)$$)
  ) AS t(id, stmt)
 ORDER BY id;

DROP FUNCTION error_codes_sqlstate(text);
