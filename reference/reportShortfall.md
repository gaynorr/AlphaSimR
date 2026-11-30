# Report a selection shortfall

Raises a warning or an error, or does nothing, according to onShortfall.
The condition carries the call of the selection function rather than of
this helper, so the message names the function the user called.

## Usage

``` r
reportShortfall(msg, onShortfall, errorMsg = msg, call = sys.call(-1))
```

## Arguments

- msg:

  the message for a warning, which says what is returned

- onShortfall:

  "warning", "error" or "none"

- errorMsg:

  the message for an error, which must not say that anything is returned

- call:

  the call to report
