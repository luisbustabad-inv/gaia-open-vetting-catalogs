"""Allow running ``python -m gaia_vetting ...`` directly offline."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
