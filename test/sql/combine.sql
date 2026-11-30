-- partitioned table: two partitions, each containing a sketch with vastly
-- different alpha values and bucket counts
CREATE TABLE digest_combine_test(k int, d ddsketch) PARTITION BY LIST (k);
CREATE TABLE digest_combine_test_1 PARTITION OF digest_combine_test FOR VALUES IN (1);
CREATE TABLE digest_combine_test_2 PARTITION OF digest_combine_test FOR VALUES IN (2);

DO $$
DECLARE
    v_version numeric;
BEGIN

    SELECT substring(setting from '\d+')::numeric INTO v_version FROM pg_settings WHERE name = 'server_version';

    -- GUCs common for all versions
    PERFORM set_config('parallel_setup_cost', '0', false);
    PERFORM set_config('parallel_tuple_cost', '0', false);
    PERFORM set_config('max_parallel_workers_per_gather', '2', false);

    -- 9.6 used somewhat different GUC name for relation size
    IF v_version < 10 THEN
        PERFORM set_config('min_parallel_relation_size', '0', false);
    ELSE
        PERFORM set_config('min_parallel_table_scan_size', '0', false);
    END IF;

    -- parallel_leader_participation and enable_partitionwise_aggregate
    -- were introduced in 11
    IF v_version >= 11 THEN
        PERFORM set_config('parallel_leader_participation', 'off', false);
        PERFORM set_config('enable_partitionwise_aggregate', 'on', false);
    END IF;

END;
$$ LANGUAGE plpgsql;

-- incompatible sketches in each partition
INSERT INTO digest_combine_test SELECT 1, ddsketch(v * random(), 0.01, 1000) FROM generate_series(1, 1000) v;
INSERT INTO digest_combine_test SELECT 2, ddsketch(v * random(), 0.02, 1000) FROM generate_series(1, 1000) v;

-- ddsketch_combine(d1, d2)
EXPLAIN (COSTS OFF) SELECT ddsketch(d) FROM digest_combine_test;
SELECT ddsketch(d) FROM digest_combine_test;

-- do some randomized testing (but be careful not to generate sketches
-- with too few buckets)
DO $$
DECLARE
    v_scale_1  INT;
    v_scale_2  INT;
    v_alpha    DOUBLE PRECISION;
    v_buckets  INT;
    v_rows     INT;
    v_rec      RECORD;
BEGIN

    FOR v_scale_1 IN 2..5 LOOP

        FOR v_scale_2 IN 2..5 LOOP

            FOR r IN 1..10 LOOP

                TRUNCATE digest_combine_test;

                -- the same alpha value for both sketches
                v_alpha := random() * 0.1; -- max alpha = 0.1
                v_alpha := GREATEST(0.01, LEAST(v_alpha, 0.1));

                -- first random ddsketch
                v_buckets := pow(10, v_scale_1) + (random() * pow(10, (v_scale_1 + 1)))::int;
                v_buckets := GREATEST(500, LEAST(v_buckets, 32768));

                v_rows := (random() * v_buckets * 10);
                v_rows := GREATEST(100, LEAST(v_rows, 100000));

                -- RAISE NOTICE '% % %', v_alpha, v_buckets, v_rows;

                INSERT INTO digest_combine_test SELECT 1, ddsketch(v * random(), v_alpha, v_buckets) FROM generate_series(1, v_rows) v;

                -- second random ddsketch
                v_buckets := pow(10, v_scale_2) + (random() * pow(10, (v_scale_2 + 1)))::int;
                v_buckets := GREATEST(500, LEAST(v_buckets, 32768));

                v_rows := (random() * v_buckets * 10);
                v_rows := GREATEST(100, LEAST(v_rows, 100000));

                -- RAISE NOTICE '% % %', v_alpha, v_buckets, v_rows;

                INSERT INTO digest_combine_test SELECT 2, ddsketch(v * random(), v_alpha, v_buckets) FROM generate_series(1, v_rows) v;

                -- duplicate the data enough times to reliably trigger partitionwise aggregate
                INSERT INTO digest_combine_test SELECT * FROM digest_combine_test;
                INSERT INTO digest_combine_test SELECT * FROM digest_combine_test;
                INSERT INTO digest_combine_test SELECT * FROM digest_combine_test;
                INSERT INTO digest_combine_test SELECT * FROM digest_combine_test;

                ANALYZE digest_combine_test;

                -- FOR v_rec IN EXPLAIN SELECT ddsketch(d) FROM digest_combine_test LOOP
                --    RAISE NOTICE '%', v_rec."QUERY PLAN";
                -- END LOOP;

                -- ddsketch_combine(d1, d2)
                PERFORM ddsketch(d) FROM digest_combine_test;

            END LOOP;

        END LOOP;

    END LOOP;

END;
$$ LANGUAGE plpgsql;

DROP TABLE digest_combine_test;
