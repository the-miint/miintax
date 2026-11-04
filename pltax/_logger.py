import logging


logging.basicConfig(
    style="{",
    format="{asctime} - {levelname} - {message}",
    encoding="utf-8",
    level=logging.INFO,
    datefmt="%Y-%m-%d %H:%M:%S",
)

logger = logging.getLogger(__name__)
# console = logging.StreamHandler()
# console.setFormatter(formatter)
# logger.addHandler(console)


class Logable:
    def log_info(self, msg):
        logger.info(self.format_log_entry(msg))

    def log_warning(self, msg):
        logger.warning(self.format_log_entry(msg))

    def log_error(self, msg):
        logger.error(self.format_log_entry(msg))

    def log_debug(self, msg):
        logger.debug(self.format_log_entry(msg))

    def log_critical(self, msg):
        logger.critical(self.format_log_entry(msg))

    @property
    def name(self):
        return str(self.__class__.__name__)

    def format_log_entry(self, msg):
        return f"{self.name} :: {msg}"
