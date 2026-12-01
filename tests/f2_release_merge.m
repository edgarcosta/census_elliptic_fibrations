import "tests/support/_support.m": shell_quote;

procedure test_f2_release_merge()
    script := GetCurrentDirectory() cat "/tests/support/_merge_f2_release.py";
    assert System("python3 -I " cat shell_quote(script)) eq 0;
end procedure;

test_f2_release_merge();
